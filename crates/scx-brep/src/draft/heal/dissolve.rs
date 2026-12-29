// Written for solidcorex. Apache-2.0.
//! Opt-in unification. The original faces are the reference, so a sequence
//! of small changes cannot walk the support away from the first surface.
use super::{
    BTreeMap, BTreeSet, Curve, Document, Draft, EdgeId, EdgeShape, Entity, FaceId, Healed, Length,
    Proofs, Skip, Stars, Surface, VecDeque, VertexId, Why, step_between,
};
use crate::{Brep, Changes, FaceRecord, LoopRecord, Unfinished};
use scx_num::{
    budget::{Budget, Stop},
    units::Resolution,
};

mod circular;
mod continuation;
mod overlap;
fn component_root(parent: &mut BTreeMap<FaceId, FaceId>, f: FaceId) -> FaceId {
    let mut r = f;
    while let Some(&p) = parent.get(&r) {
        if p == r {
            break;
        }
        r = p;
    }
    parent.insert(f, r);
    r
}

/// The only internal boundaries eligible for removal.
#[derive(Clone, Copy, Debug, Default)]
pub enum DissolveScope<'a> {
    /// All adjacent faces and all free vertices.
    #[default]
    Body,
    /// Both faces have to belong to the set.
    Faces(&'a BTreeSet<FaceId>),
    /// Only listed dividers or pairs of listed curve pieces.
    Edges(&'a BTreeSet<EdgeId>),
    /// Only joins at these vertices. No face merges.
    Vertices(&'a BTreeSet<VertexId>),
}

/// A single cleanup request. All ids refer to the input body.
#[derive(Debug, Clone)]
pub struct Dissolve<'a> {
    /// The selection.
    pub scope: DissolveScope<'a>,
    /// Merge faces.
    pub faces: bool,
    /// Join curve pieces.
    pub curves: bool,
    /// Also join curve pieces at ends freed by a removed divider.
    pub freed: bool,
    /// Neither remove these edges nor join them onto another.
    pub protected: BTreeSet<EdgeId>,
    /// Do not put either pair on a single face, even through a third face.
    pub separate: BTreeSet<(FaceId, FaceId)>,
}

impl Default for Dissolve<'_> {
    fn default() -> Self {
        Self {
            scope: DissolveScope::Body,
            faces: true,
            curves: true,
            freed: true,
            protected: BTreeSet::new(),
            separate: BTreeSet::new(),
        }
    }
}

/// A boundary left intact by the operation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum DissolveSkip {
    /// An explicit constraint, including a forbidden pair.
    Protected,
    /// The supports were not proved to be one oriented locus.
    Support,
    /// A near-coplanar component lacks one provable common plane.
    Ambiguous,
    /// A change of parameters could not be certified for the complete rim.
    Chart,
    /// A retained cut of a periodic surface.
    Seam,
    /// The curve would cross a real or unproved joint.
    Joint,
    /// The reason from the native merge or join planner.
    Heal(Why),
}

/// Cleanup in the original id space. No compaction is performed.
#[derive(Debug)]
pub struct Dissolved {
    /// New body and native many-to-one history, absent on a no-op.
    pub result: Option<(Brep, Changes)>,
    /// The accepted merges and joins.
    pub healed: Healed,
    /// Failed or protected candidates in the requested scope.
    pub skipped: BTreeMap<Entity, DissolveSkip>,
}

/// Invalid request or a failure of the final body checks.
#[derive(Debug)]
pub enum DissolveError {
    /// The id was not live in the input.
    Absent(Entity),
    /// Use the same zone as the input body.
    Resolution,
    /// The draft did not finish. The input is unchanged.
    Finish(Box<Unfinished>),
}

impl std::fmt::Display for DissolveError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Absent(_) => f.write_str("an element requested for cleanup is missing"),
            Self::Resolution => f.write_str("different body and document resolutions"),
            Self::Finish(_) => f.write_str("cleanup did not pass finish"),
        }
    }
}
impl std::error::Error for DissolveError {}

impl crate::Located for DissolveError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Absent(entity) => entity.loci(),
            Self::Resolution => Vec::new(),
            Self::Finish(unfinished) => unfinished.loci(),
        }
    }
}

impl Dissolve<'_> {
    fn validate(&self, b: &Brep) -> Result<(), DissolveError> {
        let face = |&f: &FaceId| b.face(f).map(|_| ()).ok_or(DissolveError::Absent(f.into()));
        let edge = |&e: &EdgeId| b.edge(e).map(|_| ()).ok_or(DissolveError::Absent(e.into()));
        self.protected.iter().try_for_each(edge)?;
        for (x, y) in &self.separate {
            face(x)?;
            face(y)?;
        }
        match self.scope {
            DissolveScope::Body => Ok(()),
            DissolveScope::Edges(s) => s.iter().try_for_each(edge),
            DissolveScope::Faces(s) => s.iter().try_for_each(face),
            DissolveScope::Vertices(s) => s.iter().try_for_each(|&v| {
                b.vertex(v)
                    .map(|_| ())
                    .ok_or(DissolveError::Absent(v.into()))
            }),
        }
    }
    fn allows(&self, e: EdgeId, a: FaceId, b: FaceId) -> bool {
        match self.scope {
            DissolveScope::Body => true,
            DissolveScope::Faces(s) => s.contains(&a) && s.contains(&b),
            DissolveScope::Edges(s) => s.contains(&e),
            DissolveScope::Vertices(_) => false,
        }
    }
}

impl Brep {
    /// Removes only proved redundancies within the given selection. Does
    /// not change the default split policy of Boolean or direct editing.
    ///
    /// # Errors
    /// Invalid input ids, a different document resolution or a failed
    /// final body check. No partial result is returned on error.
    pub fn dissolve(&self, ask: &Dissolve<'_>, doc: &Document) -> Result<Dissolved, DissolveError> {
        ask.validate(self)?;
        if self.resolution() != doc.resolution() {
            return Err(DissolveError::Resolution);
        }
        let mut d = self.edit();
        let mut out = Dissolved {
            result: None,
            healed: Healed::default(),
            skipped: BTreeMap::new(),
        };
        let mut stars = Stars::of(&d.t);
        let mut sources = Sources {
            input: self,
            absorbed: BTreeMap::new(),
        };
        let mut snapshot = None;
        loop {
            let view = snapshot.as_ref().unwrap_or(self);
            let start = out.healed.faces.len();
            let joints = out.healed.edges.len();
            if ask.faces && !matches!(ask.scope, DissolveScope::Vertices(_)) {
                d.unify(view, ask, *doc, &mut stars, &mut out, &sources);
            }
            if ask.curves {
                d.unify_curves(self, ask, *doc, &mut stars, &mut out);
            }
            // Only a whole, unconstrained body authorizes considering a
            // newly formed neighbourhood. Every pass consumes an entity.
            if !matches!(ask.scope, DissolveScope::Body)
                || !ask.separate.is_empty()
                || start == out.healed.faces.len() && joints == out.healed.edges.len()
            {
                break;
            }
            for m in out.healed.faces.iter().skip(start) {
                let prior = sources.absorbed.remove(&m.absorbed).unwrap_or_default();
                let ids = sources.absorbed.entry(m.survivor).or_default();
                ids.push(m.absorbed);
                ids.extend(prior);
            }
            // A shared read view of the same draft. No finish or history
            // composition between passes, and no copies per candidate.
            snapshot = Some(Self::from_tables(d.t.clone(), self.resolution(), false));
            out.skipped
                .retain(|_, reason| matches!(reason, DissolveSkip::Seam | DissolveSkip::Protected));
        }
        if d.unite_poles(ask) || !out.healed.faces.is_empty() || !out.healed.edges.is_empty() {
            out.result = Some(d.finish(doc).map_err(DissolveError::Finish)?);
        }
        Ok(out)
    }
}

// Retest each absorbed support against the original geometry before
// allowing another change of frame. Coincidence is not transitive.
struct Sources<'a> {
    input: &'a Brep,
    absorbed: BTreeMap<FaceId, Vec<FaceId>>,
}
impl Sources<'_> {
    fn agree(&self, root: FaceId, id: FaceId, target: &Surface) -> bool {
        self.absorbed.get(&id).into_iter().flatten().all(|&old| {
            self.input.face(old).is_some_and(|f| {
                f.surface() == target || same(self.input, root, old, target, f.surface()).is_some()
            })
        })
    }
}

type Pair = (FaceId, FaceId);
fn pair(a: FaceId, b: FaceId) -> Pair {
    (a.min(b), a.max(b))
}

// Recognition must establish the entire trimmed domain and its normal
// side. In particular a candidate obtained from samples is not a proof.
fn analytic(body: &Brep, id: FaceId) -> Option<Surface> {
    let f = body.face(id)?;
    let s = f.surface();
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Some(s.clone());
    }
    let tol = precision(body, id)?;
    let uv = f.uv_box()?;
    // A translated line spans a plane. Its constant normal is given
    // by the two generators, including for a regular unmoved offset.
    let offset = s.unmoved_offset(uv);
    let base = offset.map_or(s, scx_surface::Offset::base);
    if let Surface::Procedural(p) = base
        && let scx_surface::Definition::Extrusion(e) = p.definition()
        && let scx_surface::Generator::Line { origin, direction } = e.generator()
    {
        use scx_num::{frame::Frame, interval::Ivl};
        let h = Frame::new(origin, direction.cross(e.along()), direction)?;
        let n = h.z().as_vec().map(Ivl::from);
        let rise = |v: scx_num::vector3d::Vec3, t: f64| v.map(Ivl::from).dot(n) * Ivl::from(t);
        let span = rise(direction, uv.min().x.abs().max(uv.max().x.abs())).mag()
            + rise(e.along(), uv.min().y.abs().max(uv.max().y.abs())).mag();
        if span > tol.zone().mm() {
            return None;
        }
        let h = if let Some(o) = offset {
            h.offset(o.distance().mm())?
        } else {
            h
        };
        return Some(Surface::Plane(scx_surface::Plane::new(h)));
    }
    let found = scx_surface::recognize_revolution(s, &uv, tol.zone_accuracy()).or_else(|| {
        scx_surface::recognize(
            s,
            &uv,
            tol.zone_accuracy(),
            &mut Budget::new(65536),
            &Stop::new(),
        )
        .ok()
        .flatten()
    })?;
    (found.owed.is_empty() && found.short.is_none() && found.deviation.mm() <= tol.zone().mm())
        .then_some(found.surface)
}

// Require roundoff-scale agreement, never the (usually much wider)
// modelling tolerance alone. Compare each face to the original anchor
// and test drift over the union of their trims in both directions.
fn precision(body: &Brep, id: FaceId) -> Option<Resolution> {
    let size = body.face(id)?.bounding_box()?.max_length();
    Resolution::new(Length::from_mm(
        (64. * f64::EPSILON * size).min(body.resolution().zone().mm() / 16.),
    ))
}

fn same(body: &Brep, a: FaceId, b: FaceId, x: &Surface, y: &Surface) -> Option<bool> {
    let like =
        |x: Length, y: Length| (x.mm() - y.mm()).abs() <= 64. * f64::EPSILON * x.mm().min(y.mm());
    let parallel = |p: &scx_num::frame::Frame, q: &scx_num::frame::Frame| {
        p.z().cross(*q.z()).length() <= 64. * f64::EPSILON
    };
    let flip = match (x, y) {
        (Surface::Plane(p), Surface::Plane(q)) if parallel(p.frame(), q.frame()) => {
            p.frame().z().dot(*q.frame().z()) < 0.
        }
        (Surface::Cylinder(p), Surface::Cylinder(q))
            if parallel(p.frame(), q.frame()) && like(p.radius(), q.radius()) =>
        {
            p.sense() != q.sense()
        }
        (Surface::Cone(p), Surface::Cone(q))
            if parallel(p.frame(), q.frame())
                && (p.half_angle().abs() - q.half_angle().abs()).abs() <= 64. * f64::EPSILON =>
        {
            p.sense() != q.sense()
        }
        (Surface::Sphere(p), Surface::Sphere(q)) if like(p.radius(), q.radius()) => {
            p.sense() != q.sense()
        }
        (Surface::Torus(p), Surface::Torus(q))
            if parallel(p.frame(), q.frame())
                && like(p.major(), q.major())
                && like(p.minor(), q.minor()) =>
        {
            p.sense() != q.sense()
        }
        _ => return None,
    };
    let over = body
        .face(a)?
        .bounding_box()?
        .union(body.face(b)?.bounding_box()?);
    // A plane origin can be placed at the opposite end of the face.
    // Account for cancellation in the two frame origins, independently
    // of later enlargement of the trim. An axial step has no such
    // cancellation and must not be hidden by a long orthogonal side.
    let scale = match (x, y) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let delta = p.frame().origin() - q.frame().origin();
            let dot_size = |n: scx_num::vector3d::Vec3| {
                (delta.x * n.x).abs() + (delta.y * n.y).abs() + (delta.z * n.z).abs()
            };
            let terms = dot_size(*p.frame().z()).max(dot_size(*q.frame().z()));
            let normal = |p: &scx_surface::Plane| *p.frame().z();
            if delta.dot(normal(p)).abs().max(delta.dot(normal(q)).abs())
                > 64. * f64::EPSILON * terms
            {
                return None;
            }
            over.max_distance_to_point(p.frame().origin())
                .max(over.max_distance_to_point(q.frame().origin()))
                .max(terms)
        }
        (Surface::Cylinder(c), _) => c.radius().mm(),
        (Surface::Cone(c), Surface::Cone(d)) => c.radius().mm().max(d.radius().mm()),
        (Surface::Torus(t), _) => t.minor().mm(),
        (Surface::Sphere(s), _) => s.radius().mm(),
        _ => return None,
    };
    let r = Resolution::new(Length::from_mm(
        (64. * f64::EPSILON * scale.max(over.max_length()))
            .min(body.resolution().zone().mm() / 16.),
    ))?;
    (scx_surface::same_surface(x, y, &over, r) && scx_surface::same_surface(y, x, &over, r))
        .then_some(flip)
}

// Prove rational polynomial identity over *both* used boxes, not just
// the common trim. A budget exit is not evidence of coincidence.
fn common_net(
    body: &Brep,
    root: FaceId,
    other: FaceId,
    target: &Surface,
) -> Option<scx_nurbs_surface::coincide::AffineMap> {
    let f = body.face(other)?;
    let proof = scx_nurbs_surface::coincide::within_budget(
        f.surface().exact_net()?,
        target.exact_net()?,
        false,
    )??;
    let used = |id| {
        let uv = body.face(id)?.uv_box()?;
        let (u, v) = (uv.x_interval(), uv.y_interval());
        Some([u.min(), u.max(), v.min(), v.max()])
    };
    (proof.covers_in_a(used(other)?) && proof.covers_in_b(used(root)?)).then_some(proof.map)
}

// Even two trims of exactly the same net can be separated by a crease.
// A knot which could run along the divider must guarantee C2 or prove analytic continuation. Checking
// a general trim's enclosure can also retain a crossing trim. For
// straight isoparametric cuts the constant coordinate alone can be
// a knot line. A transverse knot is still on the same net on both
// sides of the cut and is neither removed nor reparameterized.
fn regular_cut(
    surface: &Surface,
    u: &super::EdgeUse,
    zone: f64,
    joint: Option<&overlap::Joint>,
) -> bool {
    use scx_nurbs_surface::ParamAxis::{U, V};
    if !matches!(surface, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return true;
    }
    let super::UseGeom::Pcurve { curve, interval } = &u.geom else {
        return false;
    };
    let box2 = curve.enclose_boxed_over(interval.min(), interval.max());
    [(U, box2.x), (V, box2.y)].into_iter().all(|(axis, b)| {
        if let Surface::Procedural(p) = surface
            && !p
                .kinks_inside(axis, b.lo.next_down(), b.hi.next_up())
                .is_empty()
        {
            return false;
        }
        let Some(n) = surface.exact_net() else {
            return true;
        };
        if let scx_curve::Curve2::Line(line) = curve {
            let d = line.direction();
            if (axis == U && d.y == 0. && d.x != 0.) || (axis == V && d.x == 0. && d.y != 0.) {
                return true;
            }
        }
        n.knot_lines(axis, b.lo.next_down(), b.hi.next_up())
            .is_some_and(|mut lines| {
                lines.all(|k| {
                    k.times + 2 <= n.degree(axis)
                        || joint.is_some_and(|j| j.proves(u.edge, n, axis, k))
                        || continuation::continues(n, axis, k, zone)
                })
            })
    })
}

// Vertex, edge and face ids depend on insertion order. For planes that
// may need another chart, select anchors by the original geometry. A
// frame and its trim box are invariant under renumbering.
fn plane_order(body: &Brep, graph: &BTreeMap<FaceId, BTreeSet<FaceId>>) -> Vec<FaceId> {
    let mut ids = graph.keys().copied().collect::<Vec<_>>();
    let key = |id: FaceId| {
        let f = body.face(id)?;
        let Surface::Plane(p) = f.surface() else {
            return None;
        };
        let frame = p.frame();
        let o = frame.origin();
        let z = frame.z();
        let x = frame.x();
        let bounds = f.bounding_box()?;
        let (a, b) = (bounds.min(), bounds.max());
        Some(
            [
                a.x, a.y, a.z, b.x, b.y, b.z, o.x, o.y, o.z, z.x, z.y, z.z, x.x, x.y, x.z,
            ]
            .map(|v| {
                let bits = v.to_bits();
                if v.is_sign_negative() {
                    !bits
                } else {
                    bits ^ (1 << 63)
                }
            }),
        )
    };
    ids.sort_by_cached_key(|&id| key(id));
    ids
}

// A plane whose normal or offset disagrees with that of a neighbour
// can be a genuine feature even if the two lie within a document
// zone. Keep its frame as a barrier. A disagreement must not freeze
// an entire connected sheet: other cuts can still be cleaned up on
// either side, using the original frame and the usual strict checks.
fn ambiguous_planes(
    body: &Brep,
    cuts: &BTreeMap<Pair, Vec<EdgeId>>,
    graph: &BTreeMap<FaceId, BTreeSet<FaceId>>,
) -> (BTreeSet<FaceId>, Vec<FaceId>) {
    let may_reframe = |&(a, b): &Pair| {
        let (Some(x), Some(y)) = (body.face(a), body.face(b)) else {
            return false;
        };
        matches!((x.surface(), y.surface()), (Surface::Plane(p), Surface::Plane(q))
            if p != q && p.frame().z().dot(*q.frame().z()).abs() >= 0.5)
    };
    if !cuts.keys().any(may_reframe) {
        return (BTreeSet::new(), graph.keys().copied().collect());
    }
    let mut links = BTreeMap::new();
    let mut joints = Vec::new();
    let mut planes = BTreeSet::new();
    for &(a, b) in cuts.keys() {
        let (Some(x), Some(y)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let (Surface::Plane(p), Surface::Plane(q)) = (x.surface(), y.surface()) else {
            continue;
        };
        if p != q {
            if p.frame().z().dot(*q.frame().z()).abs() < 0.5 {
                continue;
            }
            let (Some(i), Some(j)) = (x.bounding_box(), y.bounding_box()) else {
                continue;
            };
            if !scx_surface::same_surface(x.surface(), y.surface(), &i.union(j), body.resolution())
            {
                continue;
            }
        }
        joints.push((a, b));
        let i = component_root(&mut links, a);
        let j = component_root(&mut links, b);
        links.insert(i.max(j), i.min(j));
        planes.extend([a, b]);
    }
    let mut uncertain = BTreeSet::new();
    let mut roots = BTreeMap::new();
    let order = plane_order(body, graph);
    let mut anchors = BTreeMap::new();
    for &id in order.iter().filter(|id| planes.contains(*id)) {
        let root = *anchors.entry(component_root(&mut links, id)).or_insert(id);
        roots.insert(id, root);
        if root == id || uncertain.contains(&root) {
            continue;
        }
        let (Some(x), Some(y)) = (body.face(root), body.face(id)) else {
            continue;
        };
        if x.surface() != y.surface() && same(body, root, id, x.surface(), y.surface()).is_none() {
            uncertain.insert(root);
        }
    }
    let mut keep = BTreeSet::new();
    for (a, b) in joints {
        if roots.get(&a).is_some_and(|r| uncertain.contains(r))
            && let (Some(x), Some(y)) = (body.face(a), body.face(b))
            && x.surface() != y.surface()
            && same(body, a, b, x.surface(), y.surface()).is_none()
        {
            keep.extend([a, b]);
        }
    }
    (keep, order)
}

impl Draft {
    // Name only an actual pole of the support. Rewriting the parameter
    // rectangle can perturb its coordinates by rounding, even for an
    // exactly collapsed row. Test the two ends of a line against the
    // same certified side; this also bounds its entire transverse range.
    fn polar_lines(s: &Surface) -> Vec<(bool, f64, f64)> {
        use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
        let round = 64. * f64::EPSILON;
        if let Surface::Nurbs(n) = s {
            let u = n.domain().x_interval();
            let v = n.domain().y_interval();
            return [
                (UMin, true, u.min(), u),
                (UMax, true, u.max(), u),
                (VMin, false, v.min(), v),
                (VMax, false, v.max(), v),
            ]
            .into_iter()
            .filter(|(side, ..)| s.collapsed_side(*side))
            .map(|(_, x, h, r)| (x, h, round * (r.max() - r.min())))
            .collect();
        }
        s.pole_lines()
            .into_iter()
            .flatten()
            .map(|p| (false, p.v, 0.))
            .collect()
    }

    // A cut through a pole may leave one collapsed record per sector.
    // They describe consecutive pieces of one parameter line, not extra
    // vertices. Keep one use for each uninterrupted run. A shared use,
    // a protected edge or a different record is a hard boundary.
    fn unite_poles(&mut self, ask: &Dissolve<'_>) -> bool {
        use super::{EdgeUse, UseGeom};
        if !ask.curves || matches!(ask.scope, DissolveScope::Vertices(_)) {
            return false;
        }
        let mut faces = BTreeSet::new();
        for (id, g) in self.t.edges.iter() {
            if g.shape != EdgeShape::Collapsed || ask.protected.contains(&id) {
                continue;
            }
            if let Some([fin]) = self.t.adjacency.get(id).map(|a| a.fins.as_slice())
                && ask.allows(id, fin.face, fin.face)
            {
                faces.insert(fin.face);
            }
        }
        let mut changed = false;
        for face in faces {
            let Some(r) = self.t.faces.get(face) else {
                continue;
            };
            let lines = Self::polar_lines(&r.surface);
            if lines.is_empty() {
                continue;
            }
            let pole = |u: &EdgeUse| {
                if ask.protected.contains(&u.edge)
                    || !ask.allows(u.edge, face, face)
                    || self.t.adjacency.get(u.edge)?.fins.len() != 1
                {
                    return None;
                }
                let edge = self.t.edges.get(u.edge)?;
                if edge.shape != EdgeShape::Collapsed || edge.ends[0] != edge.ends[1] {
                    return None;
                }
                let UseGeom::Pcurve {
                    curve: curve @ scx_curve::Curve2::Line(_),
                    interval,
                } = &u.geom
                else {
                    return None;
                };
                let a = curve.point(interval.min());
                let b = curve.point(interval.max());
                // On an analytic support, consecutive collapsed uses at
                // exactly the same latitude cover the same locus after
                // joining. A cone's computed apex can round to a different
                // last bit from that shared, stored parameter. Compare the
                // actual constant ordinates without moving either one.
                if !matches!(r.surface, Surface::Nurbs(_)) {
                    return (a.y == b.y).then_some((edge, (false, a.y)));
                }
                let mut candidates = lines.iter().copied().filter(|(x, h, r)| {
                    let (p, q) = if *x { (a.x, b.x) } else { (a.y, b.y) };
                    (p - *h).abs().max((q - *h).abs()) <= *r
                });
                let (axis, station, _) = candidates.next()?;
                candidates
                    .next()
                    .is_none()
                    .then_some((edge, (axis, station)))
            };
            let mut merges = Vec::new();
            let mut loops = r.loops.clone();
            for lp in &mut loops {
                let Some(i) = lp.uses.iter().position(|u| pole(u).is_none()) else {
                    continue;
                };
                let mut uses: Vec<EdgeUse> = Vec::with_capacity(lp.uses.len());
                lp.uses.rotate_left(i);
                for u in lp.uses.drain(..) {
                    if let Some(prev) = uses.last_mut()
                        && let (Some((a, x)), Some((b, y))) = (pole(prev), pole(&u))
                        && x == y
                        && a.ends == b.ends
                        && prev.sense == u.sense
                        && a.accuracy == b.accuracy
                        && prev.bound == u.bound
                        && let Some(g @ UseGeom::Pcurve { .. }) = super::run_over(prev, &u)
                    {
                        merges.push((u.edge, prev.edge));
                        prev.geom = g;
                    } else {
                        uses.push(u);
                    }
                }
                lp.uses = uses;
            }
            if !merges.is_empty() {
                self.edit_face(face, |r| r.loops = loops);
                for (gone, keep) in merges {
                    self.merge_edge(gone, keep);
                }
                changed = true;
            }
        }
        changed
    }

    // Two trims can meet across the first and last parameter of the
    // same net. Prefer an exact common chart when the wall is circular:
    // translating a fitted trim does not make the opposite chart exact.
    fn circular_pair(
        &self,
        body: &Brep,
        a: FaceId,
        b: FaceId,
        doc: Document,
    ) -> Option<[FaceRecord; 2]> {
        let mut budget = Budget::new(65536);
        let stop = Stop::new();
        let x = Surface::Cylinder(body.circular_wall(a, &mut budget, &stop)?);
        let y = Surface::Cylinder(body.circular_wall(b, &mut budget, &stop)?);
        if same(body, a, b, &x, &y)? {
            return None;
        }
        let chart = |id| {
            let f = body.face(id)?.record();
            let loops = self.chart(f, &x, false, doc)?;
            Some(FaceRecord::new(x.clone(), f.sides, loops))
        };
        Some([chart(a)?, chart(b)?])
    }

    fn chart(
        &self,
        f: &FaceRecord,
        to: &Surface,
        flip: bool,
        doc: Document,
    ) -> Option<Vec<LoopRecord>> {
        let mut all = Vec::new();
        for l in &f.loops {
            let mut seq = Vec::new();
            for u in &l.uses {
                if self.t.adjacency.get(u.edge)?.fins.len() > 2
                    && self.t.edges.get(u.edge)?.shape != EdgeShape::Collapsed
                {
                    return None;
                }
                seq.push((u.edge, if flip { u.sense.reversed() } else { u.sense }));
            }
            if flip {
                seq.reverse();
            }
            all.push(seq);
        }
        let loops = self.exact_loops(to, &all, &doc).ok()?;
        for (before, after) in f.loops.iter().zip(&loops) {
            if before.is_outer(&f.surface)? != after.is_outer(to)? {
                return None;
            }
        }
        Some(loops)
    }
    fn unify(
        &mut self,
        body: &Brep,
        ask: &Dissolve<'_>,
        doc: Document,
        stars: &mut Stars,
        out: &mut Dissolved,
        sources: &Sources<'_>,
    ) {
        let mut graph = BTreeMap::<FaceId, BTreeSet<FaceId>>::new();
        let mut cuts = BTreeMap::<Pair, Vec<EdgeId>>::new();
        let mut allowed = BTreeSet::new();
        let mut apart = BTreeMap::<FaceId, BTreeSet<FaceId>>::new();
        for &(a, b) in &ask.separate {
            apart.entry(a).or_default().insert(b);
            apart.entry(b).or_default().insert(a);
        }
        for edge in body.edges() {
            let e = edge.id();
            let Some([a, b]) = body.edge_face_pair(e) else {
                continue;
            };
            if a == b && ask.allows(e, a, b) {
                out.skipped.insert(
                    e.into(),
                    if ask.protected.contains(&e) {
                        DissolveSkip::Protected
                    } else {
                        DissolveSkip::Seam
                    },
                );
            }
            if a == b || !matches!(edge.shape(), EdgeShape::Curve { .. }) {
                continue;
            }

            if !ask.allows(e, a, b) {
                continue;
            }
            if ask.protected.contains(&e) || apart.get(&a).is_some_and(|s| s.contains(&b)) {
                out.skipped.insert(e.into(), DissolveSkip::Protected);
                continue;
            }
            cuts.entry(pair(a, b)).or_default().push(e);
            graph.entry(a).or_default().insert(b);
            graph.entry(b).or_default().insert(a);
            allowed.insert(e);
        }
        let (ambiguous, order) = ambiguous_planes(body, &cuts, &graph);
        let mut runs = [
            overlap::chain::Runs::default(),
            overlap::chain::Runs::default(),
        ];
        let mut taken = BTreeSet::new();
        let mut kinds = BTreeMap::new();
        for &root in order
            .iter()
            .filter(|id| ambiguous.contains(*id))
            .chain(&order)
        {
            if !taken.insert(root) {
                continue;
            }
            let Some(base) = body.face(root) else {
                continue;
            };
            let mut group = BTreeSet::from([root]);
            let mut todo = VecDeque::from([root]);
            let mut target = base.surface().clone();
            let mut changed = BTreeMap::new();
            let mut joint = None;
            if matches!(target, Surface::Nurbs(_)) && !sources.absorbed.contains_key(&root) {
                for (axis, strips) in [
                    scx_nurbs_surface::ParamAxis::U,
                    scx_nurbs_surface::ParamAxis::V,
                ]
                .into_iter()
                .zip(&mut runs)
                {
                    let (used, cuts) = (&taken, &cuts);
                    let next = |f| {
                        graph.get(&f).into_iter().flatten().filter_map(move |&id| {
                            if id != root && used.contains(&id)
                                || sources.absorbed.contains_key(&id)
                            {
                                return None;
                            }
                            let &[e] = cuts.get(&pair(f, id))?.as_slice() else {
                                return None;
                            };
                            Some((id, e))
                        })
                    };
                    if let Some(chain) = strips.take(body, root, axis, next)
                        && chain.keys().all(|id| *id == root || !taken.contains(id))
                        && chain.keys().all(|id| {
                            apart
                                .get(id)
                                .is_none_or(|others| others.iter().all(|b| !chain.contains_key(b)))
                        })
                    {
                        group.extend(chain.keys().copied());
                        taken.extend(chain.keys().copied());
                        changed = chain;
                        todo.clear();
                        break;
                    }
                }
            }
            let mut seen = BTreeSet::new();
            while let Some(a) = todo.pop_front() {
                for &b in graph.get(&a).into_iter().flatten() {
                    if taken.contains(&b) || !seen.insert(b) {
                        continue;
                    }
                    let Some(f) = body.face(b) else {
                        continue;
                    };
                    let mut reject = |why| {
                        for &e in cuts
                            .get(&pair(a, b))
                            .into_iter()
                            .flatten()
                            .filter(|e| allowed.contains(*e))
                        {
                            out.skipped.insert(e.into(), why);
                        }
                    };
                    if apart.get(&b).is_some_and(|set| !group.is_disjoint(set)) {
                        reject(DissolveSkip::Protected);
                        continue;
                    }
                    let rec = f.record();

                    if rec.surface != target {
                        if ambiguous.contains(&b) {
                            reject(DissolveSkip::Ambiguous);
                            continue;
                        }
                        if !sources.agree(root, b, &target) {
                            reject(DissolveSkip::Support);
                            continue;
                        }
                        if rec.sides == base.record().sides {
                            if let Some(updated) = overlap::marked(body, b, &target) {
                                changed.insert(b, updated);
                                group.insert(b);
                                taken.insert(b);
                                todo.push_back(b);
                                continue;
                            }
                            if group.len() == 1
                                && let Some(updated) = overlap::marked(body, root, &rec.surface)
                            {
                                target = rec.surface.clone();
                                changed.insert(root, updated);
                                group.insert(b);
                                taken.insert(b);
                                todo.push_back(b);
                                continue;
                            }
                        }
                        if group.len() == 1
                            && rec.sides == base.record().sides
                            && let Some(carrier) = continuation::span(
                                &target,
                                &rec.surface,
                                doc.resolution().zone().mm(),
                            )
                        {
                            target = carrier;
                            for (id, r) in [(root, base.record()), (b, rec)] {
                                let mut updated = r.clone();
                                updated.surface = target.clone();
                                changed.insert(id, updated);
                            }
                            group.insert(b);
                            taken.insert(b);
                            todo.push_back(b);
                            continue;
                        }
                        if group.len() == 1
                            && rec.sides == base.record().sides
                            && !sources.absorbed.contains_key(&root)
                            && !sources.absorbed.contains_key(&b)
                            && let Some([e]) = cuts.get(&pair(root, b)).map(Vec::as_slice)
                            && let Some(([first, second], proved)) =
                                overlap::pair(body, base.record(), rec, *e)
                        {
                            joint = proved;
                            target = first.surface.clone();
                            changed.insert(root, first);
                            changed.insert(b, second);
                            group.insert(b);
                            taken.insert(b);
                            todo.clear();
                            break;
                        }
                        if let Some(map) = common_net(body, root, b, &target) {
                            let flip = !map.keeps_orientation();
                            let mut sides = rec.sides;
                            if flip {
                                sides.reverse();
                            }
                            if sides != base.record().sides {
                                reject(DissolveSkip::Heal(Why::Sides));
                                continue;
                            }
                            let loops = if !map.swap_uv
                                && map.au == 1.
                                && map.av == 1.
                                && map.bu == 0.
                                && map.bv == 0.
                            {
                                rec.loops.clone()
                            } else if let Some(ls) = self.chart(rec, &target, flip, doc) {
                                ls
                            } else {
                                reject(DissolveSkip::Chart);
                                continue;
                            };
                            changed.insert(b, FaceRecord::new(target.clone(), sides, loops));
                            group.insert(b);
                            taken.insert(b);
                            todo.push_back(b);
                            continue;
                        }
                        if std::mem::discriminant(&rec.surface) != std::mem::discriminant(&target)
                            && !matches!(rec.surface, Surface::Nurbs(_) | Surface::Procedural(_))
                            && !matches!(target, Surface::Nurbs(_) | Surface::Procedural(_))
                        {
                            reject(DissolveSkip::Support);
                            continue;
                        }
                        let mut read = |id| {
                            kinds
                                .entry(id)
                                .or_insert_with(|| analytic(body, id))
                                .clone()
                        };
                        let (Some(x), Some(y)) = (read(root), read(b)) else {
                            reject(DissolveSkip::Support);
                            continue;
                        };
                        let Some(flip) = same(body, root, b, &x, &y) else {
                            reject(DissolveSkip::Support);
                            continue;
                        };
                        let Some(loops) = self.chart(rec, &x, flip, doc) else {
                            reject(DissolveSkip::Chart);
                            continue;
                        };
                        let mut other = FaceRecord::new(x.clone(), rec.sides, loops);
                        if flip {
                            other.sides.reverse();
                        }
                        if other.sides != base.record().sides {
                            reject(DissolveSkip::Heal(Why::Sides));
                            continue;
                        }
                        if x != target {
                            if !changed.is_empty()
                                || group.iter().any(|id| sources.absorbed.contains_key(id))
                            {
                                reject(DissolveSkip::Chart);
                                continue;
                            }
                            // Rechart all already accepted copies of the original spline together.
                            let replacement = group
                                .iter()
                                .map(|&id| {
                                    let old = body.face(id)?.record();
                                    let loops = self.chart(old, &x, false, doc)?;
                                    Some((id, FaceRecord::new(x.clone(), old.sides, loops)))
                                })
                                .collect::<Option<Vec<_>>>();
                            let Some(records) = replacement else {
                                reject(DissolveSkip::Chart);
                                continue;
                            };
                            changed.extend(records);
                            target = x;
                        }
                        changed.insert(b, other);
                    } else if rec.sides != base.record().sides {
                        reject(DissolveSkip::Heal(Why::Sides));
                        continue;
                    }
                    group.insert(b);
                    taken.insert(b);
                    todo.push_back(b);
                }
            }
            if group.len() < 2 {
                continue;
            }
            // Keep a full wrap together: its seam is chosen by the
            // group walker. Only rechart an isolated pair on the
            // original support, never a partial or successive merge.
            if changed.is_empty()
                && group.len() == 2
                && matches!(target, Surface::Nurbs(_))
                && let (Some(&a), Some(&b)) = (group.first(), group.last())
                && !sources.absorbed.contains_key(&a)
                && !sources.absorbed.contains_key(&b)
                && let Some([e]) = cuts.get(&pair(a, b)).map(Vec::as_slice)
                && let Some([x, y]) = body
                    .is_nurbs_cut(*e)
                    .then(|| self.circular_pair(body, a, b, doc))
                    .flatten()
                    .or_else(|| overlap::across_cut(body, a, b, *e))
            {
                changed.insert(a, x);
                changed.insert(b, y);
            }
            for (&f, rec) in &changed {
                self.edit_face(f, |r| *r = rec.clone());
            }
            let start = out.healed.faces.len();
            self.dissolve_group(&group, &allowed, doc, stars, out, joint.as_ref());
            let joined = out.healed.faces.get(start..).unwrap_or_default();
            let involved: BTreeSet<_> = joined
                .iter()
                .flat_map(|m| [m.absorbed, m.survivor])
                .collect();
            for &f in changed.keys() {
                if !involved.contains(&f)
                    && let Some(original) = body.face(f)
                {
                    self.edit_face(f, |r| *r = original.record().clone());
                }
            }
        }
    }

    // Rank cuts on the fundamental rectangle last. This is only
    // a traversal order. The actual choice of removable twins and
    // certification of all surviving pcurves remain in the planner.
    fn wrap(s: &Surface, u: &super::EdgeUse) -> bool {
        use scx_num::domain::ParamDomain;
        let domain = s.domain();
        if domain.u.period().is_none() && domain.v.period().is_none() {
            return false;
        }
        let super::UseGeom::Pcurve { curve, interval } = &u.geom else {
            return false;
        };
        let on = |x: f64, d: ParamDomain| match d {
            ParamDomain::Periodic { base, period, .. } => {
                let n = (x - base) / period;
                (n - n.round()).abs() <= 64. * f64::EPSILON * (1. + n.abs())
            }
            _ => false,
        };
        let pts = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
        pts.iter().all(|p| on(p.x, domain.u)) || pts.iter().all(|p| on(p.y, domain.v))
    }

    // Work in the surviving parameter window first. An edge on another
    // copy is a seam only if the two faces are joined by a different path.
    fn dissolve_group(
        &mut self,
        group: &BTreeSet<FaceId>,
        allowed: &BTreeSet<EdgeId>,
        doc: Document,
        stars: &mut Stars,
        out: &mut Dissolved,
        joint: Option<&overlap::Joint>,
    ) {
        let mut steps = BTreeMap::<EdgeId, &super::EdgeUse>::new();
        let mut links = BTreeMap::new();
        let mut interior = BTreeSet::new();
        let mut shifted = BTreeSet::new();
        let mut order = BTreeSet::new();
        let mut bulk = true;
        let mut steps_off_wrap = 0;
        for &f in group {
            let Some(r) = self.t.faces.get(f) else {
                return;
            };
            for u in r.loops.iter().flat_map(|l| &l.uses) {
                let e = u.edge;
                let Some([a, b]) = self.t.adjacency.get(e).map(|p| p.fins.as_slice()) else {
                    continue;
                };
                if a.face == b.face || !group.contains(&a.face) || !group.contains(&b.face) {
                    continue;
                }
                let Some(v) = steps.remove(&e) else {
                    steps.insert(e, u);
                    continue;
                };
                if !matches!(
                    self.t.edges.get(e).map(|g| &g.shape),
                    Some(EdgeShape::Curve { .. })
                ) {
                    continue;
                }
                let zone = doc.resolution().zone().mm();
                if !regular_cut(&r.surface, u, zone, joint)
                    || !regular_cut(&r.surface, v, zone, joint)
                {
                    out.skipped.insert(e.into(), DissolveSkip::Joint);
                    bulk = false;
                    continue;
                }
                if a.sense == b.sense {
                    bulk = false;
                    out.skipped
                        .insert(e.into(), DissolveSkip::Heal(Why::Orientation));
                    continue;
                }
                let shift = step_between(r, v, u, doc.resolution().zone().mm()).is_some();
                let wrap = Self::wrap(&r.surface, u);
                if allowed.contains(&e) {
                    order.insert((wrap, e));
                }
                if shift {
                    steps_off_wrap += usize::from(!wrap);
                }
                if wrap && !shift {
                    bulk = false;
                }
                if shift {
                    if allowed.contains(&e) {
                        shifted.insert(e);
                    }
                } else if allowed.contains(&e) {
                    interior.insert(e);
                    let i = component_root(&mut links, a.face);
                    let j = component_root(&mut links, b.face);
                    links.insert(i.max(j), i.min(j));
                } else {
                    bulk = false;
                }
            }
        }
        let mut all = group.iter().copied();
        let Some(root) = all.next() else {
            return;
        };
        let together = all.all(|f| component_root(&mut links, f) == root);
        // One offset seam can be kept as a whole. Multiple off-wrap
        // steps could make a staircase, so let the ordered walker choose.
        if bulk
            && steps_off_wrap <= 1
            && together
            && let Ok(plan) = self.plan_group(&group.iter().copied().collect::<Vec<_>>(), &interior)
        {
            out.healed.faces.extend(self.apply_group(plan, stars));
            for e in shifted {
                out.skipped.insert(e.into(), DissolveSkip::Seam);
            }
            return;
        }
        // Only inspect the deletion set of a plan. The other twin may
        // legitimately be protected and survive as the periodic seam.
        let none = BTreeSet::new();
        for (_, e) in order {
            if self.t.edges.get(e).is_none() {
                continue;
            }
            match self.plan_faces(e, &none, doc, true) {
                Ok(plan)
                    if plan.twins.iter().all(|i| {
                        allowed.contains(i) && !out.skipped.contains_key(&(*i).into())
                    }) =>
                {
                    let merged = self.apply_faces(plan, stars);
                    for &id in &merged.removed {
                        out.skipped.remove(&id.into());
                    }
                    out.healed.faces.push(merged);
                }
                Ok(_) => {
                    out.skipped.insert(e.into(), DissolveSkip::Protected);
                }
                Err(Skip::Left(w)) => {
                    out.skipped.insert(e.into(), DissolveSkip::Heal(w));
                }
                Err(Skip::Silent) => {
                    out.skipped.insert(e.into(), DissolveSkip::Seam);
                }
            }
        }
    }
    fn unify_curves(
        &mut self,
        body: &Brep,
        ask: &Dissolve<'_>,
        doc: Document,
        stars: &mut Stars,
        out: &mut Dissolved,
    ) {
        let freed: BTreeSet<_> = if matches!(ask.scope, DissolveScope::Body) || !ask.freed {
            BTreeSet::new()
        } else {
            out.healed
                .faces
                .iter()
                .flat_map(|f| &f.removed)
                .filter_map(|&id| body.edge(id))
                .flat_map(crate::view::Edge::ends)
                .collect()
        };
        let mut keep = BTreeSet::new();
        let mut fallback = Vec::new();
        for (v, _) in self.t.vertices.iter() {
            let &[a, b] = stars.star(v) else {
                continue;
            };
            if a == b {
                continue;
            }
            let selected = match ask.scope {
                DissolveScope::Body => true,
                DissolveScope::Vertices(s) => s.contains(&v),
                DissolveScope::Edges(s) => s.contains(&a) && s.contains(&b),
                DissolveScope::Faces(s) => [a, b].iter().all(|&id| {
                    self.t
                        .adjacency
                        .get(id)
                        .is_some_and(|p| p.fins.iter().any(|fin| s.contains(&fin.face)))
                }),
            };
            if !(selected || ask.freed && freed.contains(&v)) {
                keep.insert(v);
                continue;
            }
            if ask.protected.contains(&a) || ask.protected.contains(&b) {
                out.skipped.insert(v.into(), DissolveSkip::Protected);
                keep.insert(v);
                continue;
            }
            if self.smooth_pair(v, a, b) {
                fallback.push(v);
            } else {
                keep.insert(v);
                out.skipped.insert(v.into(), DissolveSkip::Joint);
            }
        }
        let joined = self.join_edges_with(&ask.protected, &keep, None, stars, doc);
        out.healed.edges.extend(joined.edges);
        for v in fallback {
            let &[a, b] = stars.star(v) else {
                continue;
            };
            if a == b || !self.smooth_pair(v, a, b) {
                continue;
            }
            let turn = self.facing_at(v, stars);
            if let Some(e) = turn {
                self.turn_edge(e);
            }
            let plan = self
                .splice(v, stars, doc, Proofs::Prove, &mut Budget::unlimited())
                .map_err(|why| match why {
                    super::Refusal::Left(w) => Skip::Left(w),
                    _ => Skip::Silent,
                })
                .and_then(|mut plan| {
                    self.restore_parent(a, b, &mut plan, doc)?;
                    // Preserve unrelated trims on their original surface.
                    // An exact pcurve need not be constructible anew for
                    // an imported or affinely transformed boundary.
                    let mut held = Vec::with_capacity(plan.faces.len());
                    for (id, _) in &plan.faces {
                        let mut kept = self.kept_uses(*id, &doc).ok_or(Skip::Silent)?;
                        let pieces = kept.take(plan.keep);
                        held.push((kept, pieces));
                    }
                    let one_curve = [a, b].into_iter().all(|id| {
                        matches!(
                            self.t.edges.get(id).map(|e| &e.shape),
                            Some(EdgeShape::Curve { curve, .. }) if *curve == plan.curve
                        )
                    });
                    // Temporarily expose only the proposed curve to the exact writer.
                    // The topology and lineage stay untouched until every loop is ready.
                    let g = self.edge_mut(plan.keep).ok_or(Skip::Silent)?;
                    let old = g.clone();
                    g.shape = EdgeShape::Curve {
                        curve: plan.curve.clone(),
                        interval: plan.interval,
                    };
                    g.ends = plan.ends;
                    g.accuracy.clone_from(&plan.accuracy);
                    let mut pairs = plan.faces.iter_mut().zip(held);
                    let proved = pairs.try_for_each(|((id, loops), (mut kept, pieces))| {
                        let surface = &self.t.faces.get(*id).ok_or(Skip::Silent)?.surface;
                        let seq = loops
                            .iter()
                            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
                            .collect::<Vec<_>>();
                        self.keep_angle_run(surface, &mut kept, &pieces, plan.keep, plan.gone, doc);
                        self.kept_run_on(
                            surface,
                            &mut kept,
                            &pieces,
                            plan.keep,
                            plan.gone,
                            one_curve,
                            (&doc, Proofs::Prove),
                        );
                        *loops = self
                            .exact_loops_kept(surface, &seq, &doc, &mut kept)
                            .map_err(|e| Skip::Left(Why::Pcurves(e)))?;
                        Ok(())
                    });
                    *self.edge_mut(plan.keep).ok_or(Skip::Silent)? = old;
                    proved.map(|()| plan)
                });
            match plan {
                Ok(p) => out.healed.edges.push(self.apply_join(p, stars)),
                Err(skip) => {
                    if let Some(e) = turn {
                        self.turn_edge(e);
                    }
                    let why = match skip {
                        Skip::Left(w) => DissolveSkip::Heal(w),
                        Skip::Silent => DissolveSkip::Joint,
                    };
                    out.skipped.insert(v.into(), why);
                }
            }
        }
    }

    // Never use a concatenated spline for a restriction. Restore the
    // parent's actual control net, charge the certified bound against
    // the stored piece, and make the pcurves on that same parent.
    fn restore_parent(
        &self,
        a: EdgeId,
        b: EdgeId,
        plan: &mut super::JoinPlan,
        doc: Document,
    ) -> Result<(), Skip> {
        let part = |id| {
            let g = self.t.edges.get(id)?;
            let EdgeShape::Curve {
                curve: Curve::Nurbs(net),
                interval,
            } = &g.shape
            else {
                return None;
            };
            Some((g, net, *interval))
        };
        let (Some((ga, p, i)), Some((gb, q, j))) = (part(a), part(b)) else {
            return Ok(());
        };
        if p == q {
            return Ok(());
        }
        let full = i.union(j);
        let covers =
            |d: scx_num::extent1d::Extent1d| d.min() <= full.min() && d.max() >= full.max();
        let (net, own, part) = if covers(p.domain())
            && Curve::Nurbs(p.clone())
                .nurbs_over(j)
                .is_ok_and(|r| r == **q)
        {
            (p, q, j)
        } else if covers(q.domain())
            && Curve::Nurbs(q.clone())
                .nurbs_over(i)
                .is_ok_and(|r| r == **p)
        {
            (q, p, i)
        } else {
            return Err(Skip::Left(Why::Interval));
        };
        let zone = doc.resolution().zone().mm();
        let by = scx_nurbs::deviation::distance_within(net, own, [part.min(), part.max()])
            .map_err(|_| Skip::Left(Why::Interval))?;
        if !by.is_finite() || by > zone / 16. {
            return Err(Skip::Left(Why::Interval));
        }
        let faces = plan.faces.iter().map(|(f, _)| *f).collect::<Vec<_>>();
        plan.accuracy = self
            .run_on_record(&[(a, ga), (b, gb)], by, &faces, zone)
            .map_err(Skip::Left)?;
        plan.curve = Curve::Nurbs(net.clone());
        plan.interval = full;
        Ok(())
    }

    // Native splice can concatenate arbitrary splines. Here only pieces
    // of one spline running on through a C2 knot qualify.
    fn smooth_pair(&self, v: VertexId, a: EdgeId, b: EdgeId) -> bool {
        let read = |id| {
            let g = self.t.edges.get(id)?;
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return None;
            };
            Some((
                curve,
                *interval,
                g.ends[0] == v,
                if g.ends[0] == v {
                    interval.min()
                } else {
                    interval.max()
                },
            ))
        };
        let (Some((p, ip, i, t)), Some((q, iq, j, s))) = (read(a), read(b)) else {
            return false;
        };
        let eps = 64. * f64::EPSILON;
        let aligned = |u: scx_num::vector3d::Vec3, w: scx_num::vector3d::Vec3| {
            u.cross(w).length() <= eps * u.length() * w.length()
        };
        let near = |x: Length, y: Length| (x.mm() - y.mm()).abs() <= eps * x.mm().min(y.mm());
        // An existing edge accuracy is not a licence to fill a gap.
        if p != q || t != s {
            let span = |c: &Curve, iv: scx_num::extent1d::Extent1d| {
                (c.point(iv.max()) - c.point(iv.min())).length()
            };
            if (p.point(t) - q.point(s)).length() > eps * (span(p, ip) + span(q, iq)) {
                return false;
            }
        }
        match (p, q) {
            (Curve::Line(x), Curve::Line(y)) => {
                let delta = x.origin() - y.origin();
                aligned(x.direction(), y.direction())
                    && delta.cross(x.direction()).length()
                        <= eps * delta.length() * x.direction().length()
            }
            (Curve::Circle(x), Curve::Circle(y)) => {
                near(x.radius(), y.radius())
                    && aligned(*x.frame().z(), *y.frame().z())
                    && (x.frame().origin() - y.frame().origin()).length() <= eps * x.radius().mm()
            }
            (Curve::Ellipse(x), Curve::Ellipse(y)) => {
                near(x.semi_x(), y.semi_x())
                    && near(x.semi_y(), y.semi_y())
                    && aligned(*x.frame().z(), *y.frame().z())
                    && aligned(*x.frame().x(), *y.frame().x())
                    && (x.frame().origin() - y.frame().origin()).length() <= eps * x.semi_y().mm()
            }
            (Curve::Nurbs(n), Curve::Nurbs(m)) if i != j && t == s => {
                let smooth = |net: &scx_nurbs::NurbsCurve<3>| {
                    let mult = net.knots().iter().filter(|&&k| k == t).count();
                    mult == 0 || mult + 2 <= net.degree()
                };
                if n == m {
                    return smooth(n);
                }
                // A separately stored restriction of one parent, not
                // merely a tangent spline. Require the exact restriction
                // and verify the planned result again on both intervals.
                (smooth(n) && p.nurbs_over(iq).is_ok_and(|net| net == **m))
                    || (smooth(m) && q.nurbs_over(ip).is_ok_and(|net| net == **n))
            }
            _ => i != j && p == q && t == s && !matches!(p, Curve::Nurbs(_)),
        }
    }
}
