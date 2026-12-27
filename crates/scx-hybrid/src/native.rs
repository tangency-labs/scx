// Written for solidcorex. Apache-2.0.
//! Queries on finished SCX geometry. Point samples use the kernel's floating
//! point inversions. Cell bounds use only conservative geometric enclosures.
mod cell;
mod index;
mod primitive;
mod projection;
mod report;
pub use projection::{Projection, ProjectionGradient};
mod support;
mod threshold;
use crate::kernel_error;
use crate::{NativeSolid, finite, point};
pub use cell::CellReport;
use primitive::Primitive;
use report::Estimate;
pub use report::{DistanceLimit, DistanceReport};
use scx_bodyq::{
    BodyqError, PointClass, classify_point, closest_to_point, cylinder_face, face_uv, outward_plane,
};
use scx_brep::{Brep, Document, Entity, Face, FaceId, FaceSide, UvSide};
use scx_field::{Aabb, Error, Interval, Vec3};
use scx_field_eval::Answer;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath::hypot;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::ParamAxis;
pub use threshold::Threshold;

/// Boundary witness in the source's local frame. Ties select one member in
/// kernel order and do not imply a unique closest point or normal.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Witness {
    /// Original B-rep entity, meaningful only within this snapshot.
    pub member: Entity,
    /// Boundary point in millimetres.
    pub point: Point3,
    /// Unsigned distance in millimetres.
    pub distance: Length,
    /// Whether this is the global minimum according to the numerical query.
    /// If false, only an upper estimate is available. Neither case is a
    /// floating-point error certificate. A spline's rounding past
    /// its end is not searched, so the distance may be too large by the
    /// travel [`BrepSolid::metered_only`] admits, at most 1/1024 of the
    /// resolution zone.
    /// The same limit holds for the roundings in a stored sphere's or
    /// torus's axes where the round shape stands for the stored one. It
    /// covers that exchange of frames alone, not the rounding of dot
    /// products, of the inversion or of the trim classification.
    pub exact: bool,
}

/// An owned, immutable solid snapshot in local millimetres.
pub struct BrepSolid {
    body: Brep,
    faces: Vec<FaceId>,
    // Same immutable iteration order as faces. Missing enclosures disable
    // both forms of pruning for this snapshot.
    boxes: Option<Vec<Extent3d>>,
    // Face positions and uncut trim covers for the few nets with
    // positive continuation travel. Same order as faces and boxes.
    continued: Vec<(usize, scx_num::extent2d::Extent2d)>,
    index: Option<index::FaceIndex>,
    // Indexed in full snapshot order, even when the initial search prunes faces.
    round_domains: Vec<bool>,
    // Stored only for reflected spherical strips that we could enclose.
    pole_bands: std::collections::BTreeMap<FaceId, (Extent3d, f64)>,
    legacy_limit: Option<u64>,
    // Point queries rely on the domain used to enclose each trimmed face.
    report_domains: bool,
    bounds: Aabb,
    primitive: Option<Primitive>,
}

// A face may run past an open end by a rounding. Bound the travel in
// millimetres using the whole control net. Include the homogeneous
// points divided by the stored weights as well as the Cartesian ones.
// The two representations need not round to the same position.
fn continuation(face: Face<'_>) -> Option<f64> {
    let scx_surface::Surface::Nurbs(net) = face.surface() else {
        return Some(0.);
    };
    let uv = face.uv_box()?;
    // Nothing runs past the box. This includes a face across the cut of
    // a closed net, whose control points are read a whole period.
    if face.net_reach()?.is_contained_by(&uv, 0.) {
        return Some(0.);
    }
    let (cover, past) = face.net_cover_past()?;
    if !cover.is_contained_by(&uv, 0.) {
        return None;
    }
    if past == 0. {
        // Nothing to charge only if the net repeats wherever the trim
        // leaves its knots. Any other end passed has a travel.
        let (reach, d) = (face.net_reach()?, net.domain());
        let repeats = |axis, inside| inside || net.period(axis).is_some();
        return (repeats(
            ParamAxis::U,
            d.x_min() <= reach.x_min() && reach.x_max() <= d.x_max(),
        ) && repeats(
            ParamAxis::V,
            d.y_min() <= reach.y_min() && reach.y_max() <= d.y_max(),
        ))
        .then_some(0.);
    }
    // A copied span can evaluate its parent's formula. Its own
    // control points need not bound the parent's continuation.
    if !core::ptr::eq(net.formula(), net.as_ref()) {
        return None;
    }
    let points = net.points().points();
    let mut spans = points.first()?.map(Ivl::from);
    for p in points {
        for (span, x) in spans.iter_mut().zip(p) {
            *span = span.hull(Ivl::from(*x));
        }
    }
    if let Some(weights) = net.weights() {
        let numerators = net.weighted_points()?.points();
        let weights = weights.points();
        if numerators.len() != points.len() || weights.len() != points.len() {
            return None;
        }
        for (p, &w) in numerators.iter().zip(weights) {
            if !w.is_finite() || w <= 0. {
                return None;
            }
            for (span, x) in spans.iter_mut().zip(p) {
                let q = Ivl::from(*x).div_ulp(Ivl::from(w));
                if !q.is_finite() {
                    return None;
                }
                *span = span.hull(q);
            }
        }
    }
    let diameter = norm3_upper(spans.map(|s| (s.hi - s.lo).next_up()));
    let pad = (past * diameter).next_up();
    pad.is_finite().then_some(pad)
}

fn query_error(err: BodyqError) -> Error {
    kernel_error(err.kind())
}

// The closest point on the entire supporting surface was removed.
// On a surface of revolution, the nearest angle is the query's azimuth
// (every angle ties on the axis). At that angle the meridian is a line,
// ray or circle. All local minima form one connected set of global
// minima, including the circle-centre tie. If any survived in the
// interior, this set would have crossed the searched boundary.
fn round_support(surface: &scx_surface::Surface, p: Point3, zone: f64) -> bool {
    use scx_surface::Surface;
    match surface {
        Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Cone(_) => true,
        // A stored skew or stretch can move the meridian minimum
        // across the trim.
        Surface::Torus(t) => support::torus_rim_only(t, p, zone),
        _ => false,
    }
}

// A trim can continue slightly past a pole. Do not apply the meridian
// argument to the reflected part of a sphere or the cone's other nappe.
fn within_latitudes(face: Face<'_>) -> bool {
    use scx_nurbs_surface::ParamAxis::V;
    match face.surface() {
        scx_surface::Surface::Cone(c) => face
            .uses()
            .all(|u| u.geom().stays(V, c.pole().v, c.slope() > 0.)),
        scx_surface::Surface::Sphere(_) => face.uses().all(|u| {
            u.geom().overrun(V, 0., true, 0.).is_some()
                && u.geom().overrun(V, 1., false, 0.).is_some()
        }),
        _ => true,
    }
}

impl BrepSolid {
    /// Compatibility constructor. Like [`Self::metered_only`], but permit
    /// standalone calls. Each unmetered point or witness query gets its own
    /// `query_budget`. Calls with a caller's budget never use this limit.
    pub fn new(body: Brep, query_budget: u64) -> Result<Self, Error> {
        let mut solid = Self::metered_only(body)?;
        solid.legacy_limit = Some(query_budget);
        Ok(solid)
    }

    /// Accept a validated closed solid, including one read by `scx-step`.
    /// Reject unbounded solids, sheets, wires, standalone points and spline
    /// trims whose continuation cannot be bounded within 1/1024 of the
    /// resolution zone. Both the body and face boxes carry the extra
    /// distance. Point inversions remain numerical at that resolution.
    /// Also reject a procedural trim that cannot be proved inside the
    /// kernel's box domain. Recheck orientation if it was skipped on import.
    /// The caller is still responsible for geometric validity, including
    /// absence of self-intersections.
    /// An unproved sphere trim keeps only the broad bounds, grown to
    /// cover the whole sphere. Point queries then remain undecided.
    ///
    /// Require caller-owned work and cancellation for all distance, normal,
    /// enclosure and closest-point queries. Their unmetered equivalents
    /// return [`Error::Refused`], including through registered field nodes.
    /// Snapshot construction and access to stored geometry are separate.
    pub fn metered_only(body: Brep) -> Result<Self, Error> {
        if body.faces().len() == 0
            || body
                .shells()
                .any(|s| s.wires().len() != 0 || s.lone_vertices().len() != 0)
            || body.outside().is_solid()
            || body.faces().any(|face| {
                face.shell(FaceSide::Front).region().is_solid()
                    == face.shell(FaceSide::Back).region().is_solid()
            })
        {
            return Err(Error::Unsupported);
        }
        let doc = Document::with_resolution(body.resolution());
        let (body, _) = body
            .into_draft()
            .finish(&doc)
            .map_err(|e| kernel_error(e.kind()))?;
        // Kernel inversions and internal pruning still use the original
        // face boxes, grown by at least one zone. Keep the continuation
        // well within that allowance. Include its full travel again for
        // every box used for field bounds and candidate exclusion.
        let mut pad = 0.0_f64;
        let mut continued = Vec::new();
        let limit = support::admitted(body.resolution().zone().mm());
        for (pos, face) in body.faces().enumerate() {
            let travel = continuation(face).ok_or(Error::Unsupported)?;
            if travel > limit {
                return Err(Error::Unsupported);
            }
            if travel > 0. {
                continued.push((pos, face.net_reach().ok_or(Error::Unsupported)?));
            }
            pad = pad.max(travel);
        }
        let grow = |b: Extent3d| {
            if pad == 0. {
                Some(b)
            } else {
                let lo = b.min().to_array().map(|v| (v - pad).next_down());
                let hi = b.max().to_array().map(|v| (v + pad).next_up());
                Extent3d::from_corners(lo.into(), hi.into())
            }
        };
        // A clipped procedural cap can corrupt both the closest face
        // and region classification, even with no shortlist. Bounds
        // are exposed infallibly, so decline this snapshot up front.
        let mut report_domains = true;
        let mut bx = body.bounding_box().ok_or(Error::Unsupported)?;
        for face in body.faces() {
            if !report::covers_trim(face) {
                if matches!(face.surface(), scx_surface::Surface::Procedural(_)) {
                    return Err(Error::Unsupported);
                }
                // A spherical continuation stays on its support. Use
                // the complete sphere for broad bounds only. Neither
                // classification nor a nearest witness can rely on
                // the original clipped face box in this snapshot.
                let uv = scx_num::extent2d::Extent2d::from_bounds(0., 0., 1., 1.)
                    .ok_or(Error::Defect)?;
                let whole = face.surface().box_over(uv).ok_or(Error::Unsupported)?;
                let margin = (face.rim_accuracy().map_or(0., |a| a.length().mm())
                    + body.resolution().zone().mm())
                .next_up();
                let lo = whole.min().map(|x| (x - margin).next_down());
                let hi = whole.max().map(|x| (x + margin).next_up());
                bx = bx.union(Extent3d::from_corners(lo, hi).ok_or(Error::Unsupported)?);
                report_domains = false;
            }
        }
        let bx = grow(bx).ok_or(Error::Unsupported)?;
        let bounds = Aabb::from_points(bx.min(), bx.max()).map_err(|_| Error::Unknown)?;
        let faces = body.faces().map(Face::id).collect();
        let boxes = if report_domains {
            body.faces()
                .map(|face| face.box_with_rim().and_then(grow))
                .collect::<Option<Vec<_>>>()
        } else {
            None
        };
        let round_domains: Vec<_> = body.faces().map(within_latitudes).collect();
        let pole_bands = body
            .faces()
            .zip(&round_domains)
            .filter(|(face, within)| {
                !**within && matches!(face.surface(), scx_surface::Surface::Sphere(_))
            })
            .filter_map(|(face, _)| {
                let band = support::pole_band(face)?;
                let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
                Some((face.id(), (band, rim)))
            })
            .collect();
        Ok(Self {
            index: boxes.as_deref().and_then(index::FaceIndex::new),
            boxes,
            round_domains,
            pole_bands,
            primitive: if report_domains {
                Primitive::recognize(&body)
            } else {
                None
            },
            report_domains,
            continued,
            body,
            faces,
            legacy_limit: None,
            bounds,
        })
    }

    /// Whether point queries may use the snapshot's original face boxes.
    pub(crate) fn point_domains_proved(&self) -> bool {
        self.report_domains
    }

    /// Access the unchanged native geometry for topology and display.
    #[must_use]
    pub fn body(&self) -> &Brep {
        &self.body
    }

    /// Conservative local box including source accuracy and resolution.
    #[must_use]
    pub fn spatial_bounds(&self) -> Aabb {
        self.bounds
    }

    // Only legacy point calls on snapshots explicitly created with a private
    // limit may open a new search. Never fall back here from a metered query.
    fn legacy_query<T>(
        &self,
        query: impl FnOnce(&mut Budget, &Stop) -> Result<T, Error>,
    ) -> Result<T, Error> {
        let limit = self.legacy_limit.ok_or(Error::Refused)?;
        query(&mut Budget::new(limit), &Stop::new())
    }

    /// Compatibility form of [`Self::closest_with`]. Requires [`Self::new`].
    pub fn closest(&self, p: Point3) -> Result<Witness, Error> {
        self.legacy_query(|budget, stop| self.closest_with(p, budget, stop))
    }

    /// Find a boundary witness even if the global minimum is uncertain.
    /// An unproved spherical trim costs one unit and returns [`Error::Unknown`].
    pub fn closest_with(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Witness, Error> {
        self.closest_checked(p, budget, stop).map(|(hit, _)| hit)
    }

    // Keep the face that stopped verification separate from the entity
    // that supplied the best witness. They need not be the same.
    fn closest_checked(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Witness, Option<FaceId>), Error> {
        point(p.to_array())?;
        if !self.point_domains_proved() {
            scx_field::charge(budget, stop, 1)?;
            return Err(Error::Unknown);
        }
        let search = self.nearest(p, budget, stop)?;
        let hit = search.hit;
        let distance = finite(hit.distance.mm())?;
        if !hit.point.is_finite() || distance < 0.0 {
            return Err(Error::Unknown);
        }
        let unresolved = if hit.exact
            || self.primitive.as_ref().is_some_and(|shape| {
                shape.matches_projection(p.to_array(), hit.point.to_array(), distance)
            }) {
            None
        } else {
            self.unresolved_face(p, &search, budget, stop)?
        };
        let unresolved = match unresolved {
            None => self.unresolved_continuation(p, &hit, budget, stop)?,
            face => face,
        };
        let witness = Witness {
            member: hit.member,
            point: hit.point,
            distance: hit.distance,
            exact: unresolved.is_none(),
        };
        Ok((witness, unresolved))
    }

    // Both the kernel and boundary verification accept an Inside foot
    // without a rim search. Inversion stops at the natural end, so such
    // a foot can miss a closer point on the continuation. This matters
    // even when a different face supplied the winning witness.
    fn unresolved_continuation(
        &self,
        p: Point3,
        hit: &scx_bodyq::Nearest,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, Error> {
        if self.continued.is_empty() || p == hit.point {
            return Ok(None);
        }
        let limit = support::upper(p, hit, self.body.resolution().zone().mm(), 0.);
        for &(pos, reach) in &self.continued {
            scx_field::charge(budget, stop, 1)?;
            if let (Some(boxes), Some(limit)) = (&self.boxes, limit) {
                let gap = boxes.get(pos).ok_or(Error::Defect)?.separation_lower(p);
                if gap.is_finite() && gap > limit {
                    continue;
                }
            }
            let id = *self.faces.get(pos).ok_or(Error::Defect)?;
            let foot = face_uv(&self.body, id, p, budget, stop).map_err(query_error)?;
            if foot.side != Some(UvSide::Inside) {
                continue;
            }
            let face = self.body.face(id).ok_or(Error::Defect)?;
            let scx_surface::Surface::Nurbs(net) = face.surface() else {
                return Err(Error::Defect);
            };
            let d = net.domain();
            if (reach.x_min() < d.x_min() && foot.uv.x <= d.x_min())
                || (reach.x_max() > d.x_max() && foot.uv.x >= d.x_max())
                || (reach.y_min() < d.y_min() && foot.uv.y <= d.y_min())
                || (reach.y_max() > d.y_max() && foot.uv.y >= d.y_max())
            {
                return Ok(Some(id));
            }
        }
        Ok(None)
    }

    // closest_to_point checked the trim edges for each visited face
    // without an inside foot. To promote its upper estimate, exclude every
    // competing interior minimum. An exterior projection on an eligible
    // round face leaves only the searched rim. A coincidence-band foot
    // needs other evidence.
    fn unresolved_face(
        &self,
        p: Point3,
        search: &index::Search,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, Error> {
        use scx_surface::Surface;
        let hit = &search.hit;
        let zone = self.body.resolution().zone().mm();
        let limit = support::upper(p, hit, zone, 0.);
        let shortlist = search.verification_faces(limit);
        for (i, &id) in shortlist.unwrap_or(&self.faces).iter().enumerate() {
            scx_field::charge(budget, stop, 1)?;
            // Boxes and pole checks are dense in live face order. Face IDs
            // can have gaps after edits, so never use a raw ID as a
            // position, nor a place in the shortlist.
            let pos = if shortlist.is_some() {
                self.faces.binary_search(&id).map_err(|_| Error::Defect)?
            } else {
                i
            };
            // The box includes the trimmed surface, its edges, their end
            // vertices and all their recorded accuracies. An unrelated ambiguous inverse on a
            // strictly farther face cannot disqualify this witness.
            if hit.member != Entity::Face(id)
                && let (Some(boxes), Some(limit)) = (&self.boxes, limit)
            {
                let gap = boxes.get(pos).ok_or(Error::Defect)?.separation_lower(p);
                if gap.is_finite() && gap > limit {
                    continue;
                }
            }
            let face = self.body.face(id).ok_or(Error::Defect)?;
            let foot = face_uv(&self.body, id, p, budget, stop).map_err(query_error)?;
            if foot.side == Some(UvSide::Inside) {
                continue;
            }
            let exterior = foot.side == Some(UvSide::Outside) && face.uses().next().is_some();
            if exterior
                && *self.round_domains.get(pos).ok_or(Error::Defect)?
                && round_support(face.surface(), p, zone)
            {
                continue;
            }
            if let Surface::Sphere(s) = face.surface() {
                // The trim edges have already been searched. If even
                // the complete sphere has no closer point, no omitted
                // interior extremum can improve the numerical witness.
                if support::sphere_beyond(s, p, hit.distance.mm(), zone)
                    || support::radial_edge(face, s, p, zone, budget, stop)?
                {
                    continue;
                }
                // The rim search has visited and charged every use.
                // The ordinary meridian argument applies on the nominal
                // patch up to the pole. Its cut and the reflected part
                // must both be strictly farther than the witness.
                if exterior
                    && (0.0..=1.).contains(&foot.uv.y)
                    && let Some((strip, rim)) = self.pole_bands.get(&id)
                    && support::farther(Ivl::from(strip.separation_lower(p)), p, hit, zone, *rim)
                {
                    continue;
                }
            }
            if matches!(face.surface(), Surface::Sphere(_) | Surface::Nurbs(_)) {
                for _ in face.uses() {
                    scx_field::charge(budget, stop, 1)?;
                }
                // All rim edges have already been compared. The spline
                // control hull can exclude a closer interior point even
                // when inversion lands inside the trim coincidence band.
                if let Surface::Nurbs(n) = face.surface()
                    && face
                        .net_reach()
                        .is_some_and(|uv| uv.is_contained_by(&n.domain(), 0.))
                    && support::net_beyond(n, p, hit.point, budget, stop)?
                {
                    continue;
                }
                // perf: up to 8192 cells of the face, each charged by its degree, where
                // the query was undecided at once before.
                let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
                // Near also took the rim search. A foot in the trim band
                // might itself be an interior minimum, so require the
                // same proof over the entire retained spline domain.
                let near_spline =
                    foot.side == Some(UvSide::Near) && matches!(face.surface(), Surface::Nurbs(_));
                if (exterior || near_spline)
                    && let Some(upper) = support::upper(p, hit, zone, rim)
                    && scx_bodyq::excludes_interior_minimum(
                        face,
                        p,
                        Length::from_mm(upper),
                        budget,
                        stop,
                    )
                    .map_err(query_error)?
                {
                    continue;
                }
                return Ok(Some(id));
            }
            if let Surface::Plane(plane) = face.surface()
                && (exterior
                    || (foot.side == Some(UvSide::Near)
                        && support::plane_beyond(plane.frame(), p, hit.point)))
            {
                continue;
            }
            // At a cone tip the longitude is arbitrary. The closed-form
            // foot can land in the trim band even when the independently
            // searched rim attained that same numerical minimum. Require
            // the pole itself in both reads, on the admitted nappe.
            if hit.member == Entity::Face(id)
                && foot.side == Some(UvSide::Near)
                && let Surface::Cone(c) = face.surface()
                && *self.round_domains.get(pos).ok_or(Error::Defect)?
                && foot.uv.y == c.pole().v
                && foot.point == c.pole().point
                && hit.point == foot.point
                && hit.distance == foot.gap
                && hit.distance.mm() > zone
            {
                for _ in face.uses() {
                    scx_field::charge(budget, stop, 1)?;
                }
                if face.rim_accuracy().is_none() {
                    continue;
                }
            }
            // The winning face cannot exclude itself by a support gap.
            // An exterior ring can still prove its own rim sufficient by
            // independently excluding closer stationary points inside.
            let own = hit.member == Entity::Face(id);
            let ring = exterior
                && matches!(face.surface(), Surface::Torus(t) if t.major().mm() > t.minor().mm());
            if own && !ring {
                return Ok(Some(id));
            }
            let gap = match face.surface() {
                Surface::Plane(_) => {
                    support::plane(outward_plane(&self.body, id).map_err(query_error)?, p)
                }
                Surface::Cylinder(wall) => {
                    let c = cylinder_face(&self.body, id).map_err(query_error)?;
                    support::cylinder(c, wall.frame(), p)
                }
                Surface::Cone(c) if foot.side == Some(UvSide::Near) => {
                    support::cone(c, p, budget, stop)?
                }
                Surface::Torus(t) if exterior || foot.side == Some(UvSide::Near) => {
                    support::torus(t, p, budget, stop)?
                }
                _ => return Ok(Some(id)),
            };
            for _ in face.uses() {
                scx_field::charge(budget, stop, 1)?;
            }
            let rim = face.rim_accuracy();
            if !own && support::farther(gap, p, hit, zone, rim.map_or(0., |a| a.length().mm())) {
                continue;
            }
            if ring
                && let Some(upper) =
                    support::upper(p, hit, zone, rim.map_or(0., |a| a.length().mm()))
                && scx_bodyq::excludes_interior_minimum(
                    face,
                    p,
                    Length::from_mm(upper),
                    budget,
                    stop,
                )
                .map_err(query_error)?
            {
                continue;
            }
            if foot.side == Some(UvSide::Near)
                && rim.is_none()
                && let Surface::Cylinder(c) = face.surface()
                && support::cylinder_tie(c, p, hit.point, hit.distance.mm())
            {
                continue;
            }
            return Ok(Some(id));
        }
        Ok(None)
    }

    /// Classify a local point even when the nearest boundary point is uncertain.
    /// Charges one unit plus the kernel's classification work. If the original
    /// face boxes are unproved, charges just one and returns [`Error::Unsupported`].
    /// Resolve region and boundary identifiers against [`Self::body`].
    pub fn classify_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<PointClass, Error> {
        point(p.to_array())?;
        scx_field::charge(budget, stop, 1)?;
        if !self.point_domains_proved() {
            return Err(Error::Unsupported);
        }
        classify_point(&self.body, p, budget, stop).map_err(query_error)
    }

    /// Signed distance in the body's local frame. An uncertain nearest
    /// point, unproved sphere trim or ambiguous classification returns an
    /// undecided answer. An unproved trim costs one unit.
    pub fn distance_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<Length>, Error> {
        match self.query(p.to_array(), budget, stop) {
            Ok(d) => Ok(Answer::Value(Length::from_mm(d))),
            Err(Error::Unknown) => Ok(Answer::Undecided { node: None }),
            Err(e) => Err(e),
        }
    }

    /// Signed point estimate with a shared budget. Upper estimates and the
    /// kernel's nonzero coincidence band never determine a signed result.
    pub fn query(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        match self.estimate(p, budget, stop)? {
            Estimate::Value(d) => Ok(d),
            Estimate::Undecided(_) => Err(Error::Unknown),
        }
    }

    fn estimate(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Estimate, Error> {
        // Skip global inversion only when native supports give an analytic
        // distance and the entire point interval clears the coincidence band.
        if self.point_domains_proved()
            && let Some(shape) = &self.primitive
            && shape.samples()
        {
            point(p)?;
            scx_field::charge(budget, stop, 1)?;
            let range = shape.bounds(Aabb { min: p, max: p })?;
            let zone = self.body.resolution().zone().mm();
            if range.lo > zone || range.hi < -zone {
                return shape.sample(p).map(Estimate::Value);
            }
        }
        let point = Point3::from(p);
        let (hit, unresolved) = self.closest_checked(point, budget, stop)?;
        if let Some(face) = unresolved {
            return Ok(Estimate::Undecided(DistanceLimit::Nearest { face }));
        }
        self.classified(point, hit.distance.mm(), budget, stop)
    }

    fn classified(
        &self,
        point: Point3,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Estimate, Error> {
        match self.classify_at(point, budget, stop)? {
            PointClass::On(_) if d == 0.0 => Ok(Estimate::Value(0.0)),
            PointClass::On(member) => Ok(Estimate::Undecided(DistanceLimit::Sign {
                member: Some(member),
            })),
            PointClass::In(r) if d > 0.0 => {
                let region = self.body.region(r).ok_or(Error::Defect)?;
                Ok(Estimate::Value(if region.is_solid() { -d } else { d }))
            }
            _ => Ok(Estimate::Undecided(DistanceLimit::Sign { member: None })),
        }
    }
}

impl NativeSolid for BrepSolid {
    fn as_brep(&self) -> Option<&Self> {
        Some(self)
    }
    fn signed_distance(&self, p: Vec3) -> Result<f64, Error> {
        self.legacy_query(|budget, stop| self.query(p, budget, stop))
    }

    fn signed_distance_with(
        &self,
        p: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        self.query(p, budget, stop)
    }

    fn normal(&self, p: Vec3) -> Result<Vec3, Error> {
        self.legacy_query(|budget, stop| self.normal_with(p, budget, stop))
    }

    /// Recognised primitives use their analytic gradient. Other bodies run
    /// [`BrepSolid::projection_at`], which can visit every face even with a
    /// spatial index. This work draws on the caller's budget. A projection
    /// without a usable direction returns [`Error::Unknown`]. Both paths
    /// refuse unproved trim domains as [`BrepSolid::projection_at`] does.
    fn normal_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        point(p)?;
        stop.check().map_err(|_| Error::Cancelled)?;
        if let Some(shape) = &self.primitive {
            self.require_report_domains(p.into(), budget, stop)?;
            self.query(p, budget, stop)?;
            return shape.gradient(p);
        }
        match self.projection_at(p.into(), budget, stop)? {
            Answer::Value(Projection {
                gradient: ProjectionGradient::Direction(g),
                ..
            }) => Ok(g),
            _ => Err(Error::Unknown),
        }
    }

    fn distance_range_with(
        &self,
        cell: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.enclosure(cell)
    }

    fn distance_range(&self, cell: Aabb) -> Result<Interval, Error> {
        self.legacy_limit.ok_or(Error::Refused)?;
        self.enclosure(cell)
    }
}

impl BrepSolid {
    fn enclosure(&self, cell: Aabb) -> Result<Interval, Error> {
        cell.validate()?;
        if let Some(shape) = &self.primitive {
            let range = shape.bounds(cell)?;
            let zone = self.body.resolution().zone().mm();
            return Ok(Interval {
                lo: finite((range.lo - zone).next_down())?,
                hi: finite((range.hi + zone).next_up())?,
            });
        }
        // The solid lies inside each box halfspace. Signed distance is
        // monotone under inclusion, so each plane provides a lower bound,
        // including for interior points. Any boundary point is in the box,
        // giving an upper bound by the farthest possible separation.
        let mut lo = f64::NEG_INFINITY;
        let mut far = [0.0; 3];
        let mut separation = 0.0;
        let axes = |b: Aabb| b.min.into_iter().zip(b.max).map(|(a, b)| Ivl::new(a, b));
        for ((query, source), span) in axes(cell).zip(axes(self.bounds)).zip(&mut far) {
            let gap = query.sub_ulp(source);
            if !gap.is_finite() {
                return Err(Error::Unknown);
            }
            lo = lo.max(gap.lo).max(-gap.hi);
            if gap.mig() > 0.0 {
                // Strict separation on several axes gives a stronger
                // Euclidean bound than the strongest single halfspace.
                separation = hypot(separation, gap.mig()).next_down();
            }
            *span = gap.mag();
        }
        Ok(Interval {
            lo: if separation > 0.0 {
                lo.max(separation)
            } else {
                lo
            },
            hi: finite(norm3_upper(far))?,
        })
    }
}

#[cfg(test)]
pub(crate) mod tests;
