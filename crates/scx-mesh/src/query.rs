// Written for solidcorex. Apache-2.0.
//! Metered signed point queries on closed triangle meshes.
use crate::{Corner, MeshError, MeshRefusal, TriMesh, TriangleId, VertexId};
use core::ops::ControlFlow::{self, Break, Continue};
use scx_algo::box_tree::BoxTree;
use scx_algo::geom::triangle::{self, Crossing};
use scx_num::extent3d::Extent3d;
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
        let mut scan = Scan::new(p);
        for &ids in self.triangles() {
            stop.check()?;
            budget.charge(1)?;
            if let Break(answer) = scan.offer(self, ids) {
                return Ok(answer);
            }
        }
        Ok(Some(scan.finish()))
    }
}

struct Scan {
    p: Point3,
    best: Ivl,
    normal: Option<Vec3<Ivl>>,
    inside: bool,
}

impl Scan {
    fn new(p: Point3) -> Self {
        Self {
            p,
            best: Ivl::from(f64::INFINITY),
            normal: None,
            inside: false,
        }
    }

    fn offer(&mut self, mesh: &TriMesh, ids: [VertexId; 3]) -> ControlFlow<Option<ShellSample>> {
        let [Some(a), Some(b), Some(c)] = ids.map(|id| mesh.positions().get(id.index()).copied())
        else {
            return Break(None);
        };
        let face = [a, b, c];
        match triangle::crossing_x(self.p, face) {
            Crossing::Boundary => {
                return Break(Some(ShellSample {
                    signed: Ivl::from(0.),
                    normal: None,
                }));
            }
            Crossing::Hit(_) => self.inside = !self.inside,
            Crossing::Miss => (),
        }
        let hit = triangle::distance(self.p, face);
        let d = hit.bounds;
        if !d.is_finite() {
            return Break(None);
        }
        // Any possible tie loses the normal, including coplanar seams.
        if d.hi < self.best.lo {
            self.normal = hit.interior_cross;
        } else if d.lo <= self.best.hi {
            self.normal = None;
        }
        self.best = self.best.pointwise_min(d);
        Continue(())
    }

    fn finish(self) -> ShellSample {
        let signed = if self.inside {
            Ivl::new(-self.best.hi, -self.best.lo)
        } else {
            self.best
        };
        ShellSample {
            signed,
            normal: self.normal.and_then(Vec3::unit),
        }
    }

    fn keep(&self, b: &Extent3d) -> bool {
        let (p, a, c) = (self.p, b.min(), b.max());
        // Even a distant face can toggle parity. Include both endpoints
        // on each projected axis to retain exact boundary hits and ties.
        if p.x <= c.x && a.y <= p.y && p.y <= c.y && a.z <= p.z && p.z <= c.z {
            return true;
        }
        b.separation_lower(p) <= self.best.hi
    }
}

/// The largest coordinate the walk is taken at. The scan refuses a mesh with a face whose
/// distance overflows (from about 1e154), which a skipped face could not do. At this size the
/// products of four differences a distance is made of stay under 1e243.
const OVERFLOW_FREE: f64 = 1e60;

fn overflow_free(p: Point3) -> bool {
    p.to_array().iter().all(|x| x.abs() <= OVERFLOW_FREE)
}

/// An immutable mesh and its box tree, for repeated signed point queries.
/// Small shells (up to 32 faces) keep the direct scan and its work counts.
pub struct ShellIndex {
    mesh: TriMesh,
    tree: Option<BoxTree<Extent3d>>,
}

impl ShellIndex {
    /// Prepare a closed mesh once. As for [`TriMesh::sample_shell`], the caller
    /// establishes embedding, nondegeneracy and material winding.
    ///
    /// # Errors
    ///
    /// The mesh is empty, open or has an invalid corner.
    pub fn new(mesh: TriMesh) -> Result<Self, MeshError> {
        mesh.check_closed()?;
        if mesh.triangles().is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        let tree = if mesh.triangles().len() <= 32
            || !mesh.positions().iter().copied().all(overflow_free)
        {
            None
        } else {
            let mut boxes = Vec::with_capacity(mesh.triangles().len());
            for (i, &[a, b, c]) in mesh.triangles().iter().enumerate() {
                let one = |id: VertexId, corner| {
                    let at = Corner {
                        triangle: TriangleId(i as u32),
                        corner,
                    };
                    let p = mesh
                        .positions()
                        .get(id.index())
                        .ok_or(MeshError::Refused(MeshRefusal::IndexOutOfRange { at }))?;
                    Extent3d::from_point(*p)
                        .ok_or(MeshError::Refused(MeshRefusal::NotFinite { at }))
                };
                boxes.push(one(a, 0)?.union(one(b, 1)?).union(one(c, 2)?));
            }
            Some(BoxTree::new(&boxes))
        };
        Ok(Self { mesh, tree })
    }

    /// Query the signed distance and optional normal, with the same geometric
    /// contract as [`TriMesh::sample_shell`]. Charge one unit per node and
    /// per item box tested, including rejected boxes. Each accepted item
    /// evaluates its triangle once. Worst-case work remains linear.
    ///
    /// Against the scan the side, the upper end and every refusal are the same. A skipped face
    /// is proved farther than the upper end, but the scan's own enclosure of its distance may
    /// still reach below that by rounding. So the lower end can be tighter here, and a normal
    /// can be given that the scan leaves out; never the other way round.
    ///
    /// # Errors
    ///
    /// Cancellation or exhaustion leaves no partial result.
    pub fn sample_shell(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ShellSample>, MeshError> {
        let Some(tree) = self.tree.as_ref().filter(|_| overflow_free(p)) else {
            return self.mesh.sample_shell(p, budget, stop);
        };
        stop.check()?;
        if !p.is_finite() || self.mesh.accuracy().mm() != 0. {
            return Ok(None);
        }
        let mut scan = Scan::new(p);
        let result = tree.visit_pruned(
            &mut scan,
            // Rounded distances only affect order. Both children go through keep.
            |a, b| a.min_distance_to_point(p) > b.min_distance_to_point(p),
            |scan, b| {
                if let Err(e) = stop.check() {
                    return Break(Err(MeshError::from(e)));
                }
                if let Err(e) = budget.charge(1) {
                    return Break(Err(MeshError::from(e)));
                }
                Continue(scan.keep(b))
            },
            |scan, i| {
                let Some(&ids) = self.mesh.triangles().get(i) else {
                    return Break(Ok(None));
                };
                scan.offer(&self.mesh, ids).map_break(Ok)
            },
        );
        match result {
            Break(answer) => answer,
            Continue(()) => Ok(Some(scan.finish())),
        }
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
