// Written for solidcorex. Apache-2.0.
//! Queries on finished SCX geometry. Point samples use the kernel's floating
//! point inversions. Cell bounds use only conservative geometric enclosures.
mod index;
mod primitive;
mod support;
use crate::kernel_error;
use crate::{NativeSolid, finite, point};
use primitive::Primitive;
use scx_bodyq::{
    BodyqError, BodyqRefusal, PointClass, classify_point, closest_to_point, cylinder_face, face_uv,
    outward_plane,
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
    /// floating-point error certificate.
    pub exact: bool,
}

/// An owned, immutable solid snapshot in local millimetres.
pub struct BrepSolid {
    body: Brep,
    faces: Vec<FaceId>,
    // Same immutable iteration order as faces. Missing enclosures disable
    // both forms of pruning for this snapshot.
    boxes: Option<Vec<Extent3d>>,
    index: Option<index::FaceIndex>,
    round_domains: Vec<bool>,
    legacy_limit: Option<u64>,
    bounds: Aabb,
    primitive: Option<Primitive>,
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
fn round_support(surface: &scx_surface::Surface) -> bool {
    use scx_surface::Surface;
    match surface {
        Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Cone(_) => true,
        Surface::Torus(t) => t.major().mm() > t.minor().mm(),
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
        scx_surface::Surface::Sphere(_) => face
            .uses()
            .all(|u| u.geom().stays(V, 0., true) && u.geom().stays(V, 1., false)),
        _ => true,
    }
}

// The kernel compared both endpoints and the foot when present.
// A conic arc can have another interior minimum even when the global
// foot lies beyond its ends. A spline search clips at the end knots.
fn covered_edge(shape: &scx_brep::EdgeShape, p: Point3) -> bool {
    use scx_brep::EdgeShape;
    use scx_curve::Curve;
    match shape {
        EdgeShape::Collapsed => true,
        EdgeShape::Curve { curve, interval } => match curve {
            Curve::Line(_) | Curve::Circle(_) => true,
            Curve::Nurbs(n) => {
                interval.min() >= n.domain().min() && interval.max() <= n.domain().max()
            }
            Curve::Ellipse(_) | Curve::Parabola(_) | Curve::Hyperbola(_) => {
                curve.invert(p, Some(interval)).is_ok_and(|i| i.is_inside())
            }
            _ => false,
        },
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
    /// Reject unbounded solids, sheets, wires and standalone points. Recheck
    /// orientation if it was skipped on import. The caller is still responsible
    /// for geometric validity, including absence of self-intersections.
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
        let bx = body.bounding_box().ok_or(Error::Unsupported)?;
        let bounds = Aabb::from_points(bx.min(), bx.max()).map_err(|_| Error::Unknown)?;
        let faces = body.faces().map(Face::id).collect();
        let boxes = body
            .faces()
            .map(Face::bounding_box)
            .collect::<Option<Vec<_>>>();
        let round_domains = body.faces().map(within_latitudes).collect();
        Ok(Self {
            index: boxes.as_deref().and_then(index::FaceIndex::new),
            boxes,
            round_domains,
            primitive: Primitive::recognize(&body),
            body,
            faces,
            legacy_limit: None,
            bounds,
        })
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
    pub fn closest_with(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Witness, Error> {
        point(p.to_array())?;
        let hit = self.nearest(p, budget, stop)?;
        let distance = finite(hit.distance.mm())?;
        if !hit.point.is_finite() || distance < 0.0 {
            return Err(Error::Unknown);
        }
        Ok(Witness {
            member: hit.member,
            point: hit.point,
            distance: hit.distance,
            exact: hit.exact
                || self.primitive.as_ref().is_some_and(|shape| {
                    shape.matches_projection(p.to_array(), hit.point.to_array(), distance)
                })
                || self.boundary_minima_checked(p, &hit, budget, stop)?,
        })
    }

    // closest_to_point checked the trim edges for each visited face
    // without an inside foot. To promote its upper estimate, exclude every
    // competing interior minimum. On a cylinder, the axial derivative gives
    // 2(v - v_foot) for squared distance, even on the axis. If v_foot is
    // outside the entire trim window, a minimum must be on a trim edge.
    fn boundary_minima_checked(
        &self,
        p: Point3,
        hit: &scx_bodyq::Nearest,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        let zone = self.body.resolution().zone().mm();
        for (i, face) in self.body.faces().enumerate() {
            scx_field::charge(budget, stop, 1)?;
            let id = face.id();
            // The box includes the trimmed surface, its rim and their
            // recorded accuracies. An unrelated ambiguous inverse on a
            // strictly farther face cannot disqualify this witness.
            if hit.member != Entity::Face(id)
                && let Some(b) = self.boxes.as_ref().and_then(|boxes| boxes.get(i))
                && support::farther(Ivl::from(b.separation_lower(p)), p, hit, zone, 0.)
            {
                continue;
            }
            let foot = face_uv(&self.body, id, p, budget, stop).map_err(query_error)?;
            if foot.side == Some(UvSide::Inside) {
                continue;
            }
            let exterior = foot.side == Some(UvSide::Outside) && face.uses().next().is_some();
            // A competing face can also contribute an unfinished rim.
            for u in face.uses() {
                scx_field::charge(budget, stop, 1)?;
                if !covered_edge(u.edge().shape(), p) {
                    return Ok(false);
                }
            }
            if exterior && self.round_domains.get(i) == Some(&true) && round_support(face.surface())
            {
                continue;
            }
            if foot.side == Some(UvSide::Near)
                && hit.member != Entity::Face(id)
                && let scx_surface::Surface::Cylinder(c) = face.surface()
                && face.rim_accuracy().is_none()
                && support::cylinder_tie(c, p, hit.point, hit.distance.mm())
            {
                continue;
            }
            if hit.member != Entity::Face(id)
                && (exterior || foot.side == Some(UvSide::Near))
                && matches!(face.surface(), scx_surface::Surface::Torus(_))
                && let Some(uv) = face.uv_cover()
                && let Some(upper) = support::upper(
                    p,
                    hit,
                    zone,
                    face.rim_accuracy().map_or(0., |a| a.length().mm()),
                )
                && support::torus_farther(face.surface(), uv, p, upper, budget, stop)?
            {
                continue;
            }
            if let scx_surface::Surface::Sphere(s) = face.surface() {
                let gap = support::sphere(s, p);
                // The trim edges have already been searched. If even
                // the complete sphere has no closer point, no omitted
                // interior extremum can improve the numerical witness.
                if (gap.is_finite() && gap.mig() >= hit.distance.mm())
                    || support::radial_edge(face, s, p, budget, stop)?
                {
                    continue;
                }
            }
            if matches!(
                face.surface(),
                scx_surface::Surface::Sphere(_) | scx_surface::Surface::Nurbs(_)
            ) {
                // All rim edges have already been compared. The spline
                // control hull can exclude a closer interior point even
                // when inversion lands inside the trim coincidence band.
                if let scx_surface::Surface::Nurbs(n) = face.surface()
                    && face
                        .net_reach()
                        .is_some_and(|uv| uv.is_contained_by(&n.domain(), 0.))
                {
                    // Both accessors borrow the same optional rational net.
                    let weighted = n
                        .weighted_points()
                        .zip(n.weights())
                        .map(|(h, r)| (h.points(), r.points()));
                    if support::control_hull(
                        n.points().points(),
                        weighted,
                        p,
                        hit.point,
                        budget,
                        stop,
                    )? {
                        continue;
                    }
                }
                let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
                // Near also took the rim search. A foot in the trim band
                // might itself be an interior minimum, so require the
                // same proof over the entire retained spline domain.
                let near_spline = foot.side == Some(UvSide::Near)
                    && matches!(face.surface(), scx_surface::Surface::Nurbs(_));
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
                return Ok(false);
            }
            let gap = match outward_plane(&self.body, id) {
                Ok(_) if exterior => continue,
                Ok(_)
                    if foot.side == Some(UvSide::Near)
                        && let scx_surface::Surface::Plane(plane) = face.surface()
                        && support::plane_beyond(plane.frame(), p, hit.point) =>
                {
                    continue;
                }
                Ok(plane) => support::plane(plane, p),
                Err(BodyqError::Refused(BodyqRefusal::WrongSurface { .. })) => {
                    match cylinder_face(&self.body, id) {
                        Ok(cylinder) => support::cylinder(cylinder, p),
                        Err(BodyqError::Refused(BodyqRefusal::WrongSurface { .. })) => {
                            return Ok(false);
                        }
                        Err(e) => return Err(query_error(e)),
                    }
                }
                Err(e) => return Err(query_error(e)),
            };
            // Never use a face's own upper estimate to dismiss that face.
            if hit.member != Entity::Face(id) {
                let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
                if support::farther(gap, p, hit, zone, rim) {
                    continue;
                }
            }
            if !exterior {
                return Ok(false);
            }
            let uv = face.uv_box().ok_or(Error::Unknown)?;
            if !(foot.uv.y < uv.min().y - zone || foot.uv.y > uv.max().y + zone) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Signed distance in the body's local frame. An uncertain nearest
    /// point or ambiguous classification returns an undecided answer.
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
        // Skip global inversion only when native supports give an analytic
        // distance and the entire point interval clears the coincidence band.
        if let Some(shape) = &self.primitive {
            point(p)?;
            scx_field::charge(budget, stop, 1)?;
            let range = shape.bounds(Aabb { min: p, max: p })?;
            let zone = self.body.resolution().zone().mm();
            if range.lo > zone || range.hi < -zone {
                return shape.sample(p);
            }
        }
        let point = Point3::from(p);
        let hit = self.closest_with(point, budget, stop)?;
        let d = hit.distance.mm();
        if !hit.exact {
            return Err(Error::Unknown);
        }
        scx_field::charge(budget, stop, 1)?;
        match classify_point(&self.body, point, budget, stop).map_err(query_error)? {
            PointClass::On(_) if d == 0.0 => Ok(0.0),
            PointClass::In(r) if d > 0.0 => {
                let region = self.body.region(r).ok_or(Error::Defect)?;
                Ok(if region.is_solid() { -d } else { d })
            }
            _ => Err(Error::Unknown),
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

    fn normal_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        point(p)?;
        stop.check().map_err(|_| Error::Cancelled)?;
        let shape = self.primitive.as_ref().ok_or(Error::Unsupported)?;
        self.query(p, budget, stop)?;
        shape.gradient(p)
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
mod tests;
