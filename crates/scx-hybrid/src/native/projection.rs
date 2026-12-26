// Written for solidcorex. Apache-2.0.
//! Signed numerical projections and the evidence for using a derivative.
use super::{
    Answer, BrepSolid, Budget, Entity, Error, Estimate, Face, FaceId, Ivl, Length, Point3, Stop,
    UvSide, Vec3, Witness, closest_to_point, cylinder_face, face_uv, outward_plane, query_error,
    support,
};
use scx_bodyq::{Nearest, edge_closest_point};
use scx_brep::EdgeShape;
use scx_surface::Surface;

/// A signed estimate and one attaining point in the snapshot's local
/// millimetres. Numerical witnesses carry no rounding certificate.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct Projection {
    /// Distance to the selected boundary point, negative in material.
    pub distance: Length,
    /// Index of the face that supplied the point in kernel order.
    pub face: FaceId,
    /// Face interior or rim entity matching the selected point exactly.
    /// `None` if replay on the supporting face found no exact match.
    pub feature: Option<Entity>,
    /// Nearest point selected by the numerical query.
    pub point: Point3,
    /// Whether this projection supplies a usable signed-distance gradient.
    pub gradient: ProjectionGradient,
}

/// Evidence about differentiability at a numerical projection.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum ProjectionGradient {
    /// Signed unit direction for an isolated smooth projection.
    Direction(Vec3),
    /// A different face supplies a spatially distinct point at the
    /// same distance to within the body's coincidence zone. Only the
    /// first such competitor is reported. There can be more, for
    /// example at the centre of a cube.
    Competing {
        /// Other supporting face.
        face: FaceId,
        /// Its competing boundary point.
        point: Point3,
    },
    /// The point, feature or available separation tests leave uniqueness
    /// unsettled. This does not assert that a tie exists.
    Unresolved,
}

impl BrepSolid {
    /// Return one signed numerical projection and its supporting face.
    /// If a minimum or its sign is undecided, return an undecided answer.
    /// A missing feature match or an ambiguous derivative still leaves
    /// the signed distance and point available. The derivative check may
    /// visit every face even when the first search used a spatial index.
    ///
    /// # Errors
    /// Invalid input, exhausted work, cancellation or an underlying kernel error.
    /// An unproved procedural or spherical trim domain costs one unit and
    /// returns [`Error::Unsupported`] before the nearest-face search.
    pub fn projection_at(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Answer<Projection>, Error> {
        self.require_report_domains(p, budget, stop)?;
        let result = self
            .closest_with(p, budget, stop)
            .and_then(|hit| self.project_witness(p, hit, budget, stop));
        match result {
            Ok(result) => Ok(Answer::Value(result)),
            Err(Error::Unknown) => Ok(Answer::Undecided { node: None }),
            Err(e) => Err(e),
        }
    }

    pub(super) fn project_witness(
        &self,
        p: Point3,
        hit: Witness,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Projection, Error> {
        if !hit.exact {
            return Err(Error::Unknown);
        }
        let Estimate::Value(distance) = self.classified(p, hit.distance.mm(), budget, stop)? else {
            return Err(Error::Unknown);
        };
        let Entity::Face(id) = hit.member else {
            return Err(Error::Defect);
        };
        let face = self.body.face(id).ok_or(Error::Defect)?;
        let feature = self.projected_feature(face, p, hit.point, budget, stop)?;
        let gradient = self.projection_gradient(p, hit, feature, distance, budget, stop)?;
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(Projection {
            distance: Length::from_mm(distance),
            face: id,
            feature,
            point: hit.point,
            gradient,
        })
    }

    // The kernel names the winning face even for a boundary minimum.
    // Replay that face only. Match the actual witness, never a nearby edge.
    fn projected_feature(
        &self,
        face: Face<'_>,
        p: Point3,
        q: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Entity>, Error> {
        scx_field::charge(budget, stop, 1)?;
        let foot = face_uv(&self.body, face.id(), p, budget, stop).map_err(query_error)?;
        if foot.side == Some(UvSide::Inside) && foot.point == q {
            return Ok(Some(Entity::Face(face.id())));
        }
        for u in face.uses() {
            scx_field::charge(budget, stop, 1)?;
            let e = u.edge();
            for vertex in [e.start(), e.end()] {
                if vertex.point() == q {
                    return Ok(Some(Entity::Vertex(vertex.id())));
                }
            }
            if !matches!(e.shape(), EdgeShape::Collapsed)
                && edge_closest_point(&self.body, e.id(), p, budget, stop)
                    .map_err(query_error)?
                    .point
                    == q
            {
                return Ok(Some(Entity::Edge(e.id())));
            }
        }
        Ok(None)
    }

    fn projection_gradient(
        &self,
        p: Point3,
        hit: Witness,
        feature: Option<Entity>,
        d: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<ProjectionGradient, Error> {
        let zone = self.body.resolution().zone().mm();
        if d.abs() <= zone {
            return Ok(ProjectionGradient::Unresolved);
        }
        let nearest = Nearest {
            member: hit.member,
            point: hit.point,
            distance: hit.distance,
            exact: hit.exact,
        };
        let mut isolated = feature == Some(hit.member);
        for (i, face) in self.body.faces().enumerate() {
            scx_field::charge(budget, stop, 1)?;
            let id = face.id();
            if hit.member == Entity::Face(id) {
                // An inside foot alone does not rule out multiple minima
                // on a single spline, or the axis of a round wall.
                isolated &= match face.surface() {
                    Surface::Plane(_) => true,
                    Surface::Sphere(s) => p.distance(s.frame().origin()) > zone,
                    Surface::Cylinder(_) => {
                        let c = cylinder_face(&self.body, id).map_err(query_error)?;
                        let rho = support::cylinder(c, p).add_ulp(Ivl::from(c.radius.mm()));
                        rho.is_finite() && rho.lo > zone
                    }
                    _ => false,
                };
                continue;
            }
            if let Some(b) = self.boxes.as_ref().and_then(|boxes| boxes.get(i))
                && support::farther(Ivl::from(b.separation_lower(p)), p, &nearest, zone, 0.)
            {
                continue;
            }
            // A complete supporting surface is a lower bound for the
            // trimmed face. Include its recorded rim tolerance as well.
            let gap = match face.surface() {
                Surface::Plane(_) => Some(support::plane(
                    outward_plane(&self.body, id).map_err(query_error)?,
                    p,
                )),
                Surface::Cylinder(_) => Some(support::cylinder(
                    cylinder_face(&self.body, id).map_err(query_error)?,
                    p,
                )),
                Surface::Sphere(s) => Some(support::sphere(s, p)),
                _ => None,
            };
            if let Some(gap) = gap {
                for _ in face.uses() {
                    scx_field::charge(budget, stop, 1)?;
                }
                let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
                if support::farther(gap, p, &nearest, zone, rim) {
                    continue;
                }
            }
            isolated = false;
            if let Some(other) =
                closest_to_point(&self.body, &[id], &[], p, budget, stop).map_err(query_error)?
                && (other.distance.mm() - d.abs()).abs() <= zone
                && other.point.distance(hit.point) > zone
            {
                return Ok(ProjectionGradient::Competing {
                    face: id,
                    point: other.point,
                });
            }
        }
        if !isolated {
            return Ok(ProjectionGradient::Unresolved);
        }
        let direction = if d < 0. { hit.point - p } else { p - hit.point };
        Ok(match direction.normalized() {
            Some(unit) => ProjectionGradient::Direction(unit.as_vec().to_array()),
            None => ProjectionGradient::Unresolved,
        })
    }
}
