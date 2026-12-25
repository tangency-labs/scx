// Written for solidcorex. Apache-2.0.
//! Metered signed point queries on closed triangle meshes.
use crate::{MeshError, MeshRefusal, TriMesh};
use scx_algo::geom::triangle::{self, Crossing};
use scx_num::{
    budget::{Budget, Stop},
    interval::Ivl,
    vector3d::{Point3, Vec3},
};

/// Signed distance and a possible normal on the nearest triangle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellSample {
    /// Distance in mm, negative inside by even-odd parity.
    pub signed: Ivl,
    /// Unit normal enclosure in the triangle's winding, only for a unique
    /// nearest triangle with a strictly interior foot.
    pub normal: Option<Vec3<Ivl>>,
}

impl TriMesh {
    /// Query an embedded closed shell with exact vertex coordinates. The caller
    /// establishes embedding, nondegeneracy and outward winding. With several
    /// disjoint boundary components, interior is defined by odd crossing count.
    /// Winding must follow the material boundary for normals to point outward.
    ///
    /// Each visited triangle costs one unit. A boundary hit gives zero immediately.
    /// Return `None` for a nonfinite point, rounded input or unresolved distance.
    ///
    /// # Errors
    ///
    /// An open or empty mesh, cancellation or an exhausted budget.
    pub fn sample_shell(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ShellSample>, MeshError> {
        stop.check()?;
        self.check_closed()?;
        if self.triangles().is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        if self.accuracy().mm() != 0. || !p.is_finite() {
            return Ok(None);
        }
        let mut best = Ivl::from(f64::INFINITY);
        let mut normal = None;
        let mut inside = false;
        for &ids in self.triangles() {
            stop.check()?;
            budget.charge(1)?;
            let [Some(a), Some(b), Some(c)] =
                ids.map(|id| self.positions().get(id.index()).copied())
            else {
                return Ok(None);
            };
            let face = [a, b, c];
            match triangle::crossing_x(p, face) {
                Crossing::Boundary => {
                    return Ok(Some(ShellSample {
                        signed: Ivl::from(0.),
                        normal: None,
                    }));
                }
                Crossing::Hit(_) => inside = !inside,
                Crossing::Miss => (),
            }
            let hit = triangle::distance(p, face);
            let d = hit.bounds;
            if !d.is_finite() {
                return Ok(None);
            }
            // Any possible tie loses the normal, including coplanar seams.
            if d.hi < best.lo {
                normal = hit.interior_cross;
            } else if d.lo <= best.hi {
                normal = None;
            }
            best = best.pointwise_min(d);
        }
        let signed = if inside {
            Ivl::new(-best.hi, -best.lo)
        } else {
            best
        };
        Ok(Some(ShellSample {
            signed,
            normal: normal.and_then(Vec3::unit),
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Weld, weld};
    use scx_brep::Document;
    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn shell_queries_work_without_a_field_registry() -> Result<(), MeshError> {
        let [a, b, c, d] = [p(0., 0., 0.), p(3., 0., 0.), p(0., 3., 0.), p(0., 0., 3.)];
        let mesh = weld(
            &[[a, c, b], [a, b, d], [a, d, c], [b, c, d]],
            Weld::Exact,
            &Document::default(),
        )?;
        let stop = Stop::new();
        let mut budget = Budget::new(8);
        let inside = mesh.sample_shell(p(0.5, 0.5, 0.5), &mut budget, &stop)?;
        assert!(inside.is_some_and(|q| q.signed.hi < 0. && q.normal.is_none()));
        let above = mesh.sample_shell(p(1.5, 1.5, 1.5), &mut budget, &stop)?;
        assert!(above.is_some_and(|q| q.signed.lo > 0. && q.normal.is_some()));
        assert_eq!(budget.used(), 8);
        assert!(matches!(
            mesh.sample_shell(a, &mut budget, &stop),
            Err(MeshError::Exhausted(_))
        ));
        let mut budget = Budget::new(1);
        let boundary = mesh.sample_shell(a, &mut budget, &stop)?;
        assert!(boundary.is_some_and(|q| q.signed == Ivl::from(0.)));
        stop.set();
        assert_eq!(
            mesh.sample_shell(a, &mut budget, &stop),
            Err(MeshError::Stopped)
        );
        Ok(())
    }

    #[test]
    fn a_cavity_has_positive_distance_and_material_normals() -> Result<(), MeshError> {
        let [a, b, c, d] = [p(0., 0., 0.), p(9., 0., 0.), p(0., 9., 0.), p(0., 0., 9.)];
        let [e, f, g, h] = [p(1., 1., 1.), p(4., 1., 1.), p(1., 4., 1.), p(1., 1., 4.)];
        let outer = [[a, c, b], [a, b, d], [a, d, c], [b, c, d]];
        let cavity = [[e, f, g], [e, h, f], [e, g, h], [f, h, g]];
        let mesh = weld(&[outer, cavity].concat(), Weld::Exact, &Document::default())?;
        let mut budget = Budget::new(16);
        for z in [0.75, 1.25] {
            let sample = mesh.sample_shell(p(1.5, 1.5, z), &mut budget, &Stop::new())?;
            let expected = z - 1.;
            assert!(sample.is_some_and(|s| {
                s.signed.lo <= expected
                    && expected <= s.signed.hi
                    && s.signed.hi - s.signed.lo < 1e-10
                    && s.normal.is_some_and(|n| n.z.lo > 0.)
            }));
        }
        Ok(())
    }

    #[test]
    fn open_triangles_have_no_shell_distance() -> Result<(), MeshError> {
        let mesh = weld(
            &[[p(0., 0., 0.), p(0., 1., 0.), p(1., 0., 0.)]],
            Weld::Exact,
            &Document::default(),
        )?;
        let result = mesh.sample_shell(p(0., 0., 1.), &mut Budget::unlimited(), &Stop::new());
        assert!(matches!(
            result,
            Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
        ));
        Ok(())
    }
}
