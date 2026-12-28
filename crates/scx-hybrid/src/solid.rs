// Written for solidcorex.
//! Persistent mathematical definitions over revisioned native bodies.
mod clearance;
mod creases;
use crate::{Registry, native::BrepSolid};
use scx_field::{Aabb, Error, Graph, Id, NODE_LIMIT, Node, Provider, Vec3};
use scx_field_eval::Evaluator;
use scx_field_mesh::{Mesh, MeshError, Settings};
use scx_num::budget::{Budget, Stop};

/// A negative-inside material definition. Boolean operations compose the
/// definitions without altering topology or sampling a display mesh.
/// Zero sets can contain contacts and singularities. This type makes no
/// assertion of regularity, manifoldness or exportability as a B-rep.
#[derive(Debug, Clone, PartialEq)]
pub struct Solid(Graph);

fn inputs(node: &mut Node, mut visit: impl FnMut(&mut Id)) {
    match node {
        Node::Union(a, b)
        | Node::Intersection(a, b)
        | Node::Difference(a, b)
        | Node::Add(a, b)
        | Node::Sub(a, b)
        | Node::Mul(a, b)
        | Node::Div(a, b) => {
            visit(a);
            visit(b);
        }
        Node::Rigid { child: a, .. }
        | Node::Neg(a)
        | Node::Abs(a)
        | Node::Sqrt(a)
        | Node::Sin(a)
        | Node::Cos(a) => visit(a),
        Node::Constant(_)
        | Node::X
        | Node::Y
        | Node::Z
        | Node::Sphere { .. }
        | Node::Box { .. }
        | Node::External { .. } => {}
    }
}

impl Registry {
    pub(crate) fn raw(&self, id: u64, revision: u64) -> Result<(), Error> {
        let source = self
            .sources
            .get(&id)
            .filter(|s| s.revision == revision)
            .ok_or(Error::Missing)?;
        if source.clearance != 0. {
            return Err(Error::Unsupported);
        }
        Ok(())
    }

    /// Retain native topology and return a serializable reference to this revision.
    pub fn insert_brep(&mut self, id: u64, revision: u64, body: BrepSolid) -> Result<Solid, Error> {
        self.insert(id, revision, body, 0.)?;
        Ok(Solid(Graph {
            nodes: vec![Node::External { id, revision }],
            root: 0,
        }))
    }
    /// Borrow the exact body for topology queries or independent tessellation.
    pub fn brep(&self, id: u64, revision: u64) -> Result<&BrepSolid, Error> {
        self.sources
            .get(&id)
            .filter(|s| s.revision == revision)
            .ok_or(Error::Missing)?
            .source
            .as_brep()
            .ok_or(Error::Unsupported)
    }
}

impl Solid {
    /// Adopt a validated expression. A general scalar need not be a distance.
    pub fn from_graph(graph: Graph) -> Result<Self, Error> {
        graph.validate()?;
        Ok(Self(graph))
    }
    /// Reopen without executing authoring code. Assets resolve at bind time.
    pub fn reopen(bytes: &[u8]) -> Result<Self, Error> {
        Graph::from_bytes(bytes).map(Self)
    }
    /// The authoritative definition including revision keys.
    pub fn graph(&self) -> &Graph {
        &self.0
    }

    // Follow the same root as the execution plan. Unused nodes retain their
    // serialized IDs but cannot create a dependency on an obsolete asset.
    fn reachable(&self) -> Result<Vec<bool>, Error> {
        let mut live = vec![false; self.0.nodes.len()];
        *live.get_mut(self.0.root as usize).ok_or(Error::Invalid)? = true;
        for (i, node) in self.0.nodes.iter().enumerate().rev() {
            if live.get(i) == Some(&true) {
                let mut copy = *node;
                inputs(&mut copy, |id| {
                    if let Some(slot) = live.get_mut(*id as usize) {
                        *slot = true;
                    }
                });
            }
        }
        Ok(live)
    }

    /// Compile and verify reachable revisions, including legacy keep-outs.
    /// The shared borrow prevents replacement while the plan is live.
    pub fn bind<'a>(&self, registry: &'a Registry) -> Result<Evaluator<'a>, Error> {
        for (node, live) in self.0.nodes.iter().zip(self.reachable()?) {
            if live && let &Node::External { id, revision } = node {
                registry.resolve(id, revision)?;
            }
        }
        Evaluator::new(&self.0, Some(registry))
    }

    /// Explicitly advance every reachable instance of one reference. Preserve
    /// the original definition and node IDs. Other assets are checked at bind,
    /// allowing a host to migrate multiple changed references in any order.
    /// Require a raw replacement to avoid adding hidden clearance to a
    /// stored offset. Re-author legacy keep-outs if their clearance changed.
    pub fn rebind(&self, registry: &Registry, id: u64, old: u64, new: u64) -> Result<Self, Error> {
        if new <= old {
            return Err(Error::Invalid);
        }
        registry.raw(id, new)?;
        let mut updated = self.clone();
        let mut found = false;
        for (node, live) in updated.0.nodes.iter_mut().zip(self.reachable()?) {
            if live
                && let Node::External { id: key, revision } = node
                && *key == id
            {
                if *revision != old {
                    return Err(Error::Missing);
                }
                *revision = new;
                found = true;
            }
        }
        if !found {
            return Err(Error::Missing);
        }
        Ok(updated)
    }

    /// Generate derived display geometry in a caller-supplied padded domain.
    pub fn preview(
        &self,
        registry: &Registry,
        domain: Aabb,
        settings: Settings,
    ) -> Result<Mesh, MeshError> {
        let plan = self.bind(registry).map_err(MeshError::Field)?;
        scx_field_mesh::mesh(&plan, domain, settings)
    }

    /// Bind once and share work between meshing, field traversal and native
    /// queries. As for the standalone evaluator, plan compilation is separate.
    pub fn preview_with_budget(
        &self,
        registry: &Registry,
        domain: Aabb,
        settings: Settings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Mesh, MeshError> {
        stop.check()
            .map_err(|_| MeshError::Field(Error::Cancelled))?;
        let plan = self.bind(registry).map_err(MeshError::Field)?;
        scx_field_mesh::mesh_with_budget(&plan, domain, settings, budget, stop)
    }

    fn append(&mut self, node: Node) -> Result<Id, Error> {
        if self.0.nodes.len() >= NODE_LIMIT {
            return Err(Error::Limit);
        }
        let id = Id::try_from(self.0.nodes.len()).map_err(|_| Error::Limit)?;
        self.0.nodes.push(node);
        Ok(id)
    }

    /// Rigid placement using row-major R through Rᵀ(p − t), with t in mm.
    pub fn placed(mut self, rotation: [Vec3; 3], translation: Vec3) -> Result<Self, Error> {
        self.0.root = self.append(Node::Rigid {
            child: self.0.root,
            rotation,
            translation,
        })?;
        Self::from_graph(self.0)
    }
    /// Subtract a scalar level. Positive levels expand a true distance field.
    /// For arbitrary formulas the level has the units of the formula.
    pub fn level(mut self, value: f64) -> Result<Self, Error> {
        let level = self.append(Node::Constant(value))?;
        self.0.root = self.append(Node::Sub(self.0.root, level))?;
        Self::from_graph(self.0)
    }

    /// Offset by millimetres after verifying that the current external
    /// snapshot has no clearance of its own. The revision check persists
    /// through serialization. The host must preserve its asset namespace.
    pub fn offset_in(self, registry: &Registry, mm: f64) -> Result<Self, Error> {
        if let Some(&Node::External { id, revision }) = self.0.nodes.get(self.0.root as usize) {
            registry.raw(id, revision)?;
        }
        self.offset(mm)
    }

    /// Offset an unmodified primitive or native distance by millimetres.
    /// Prefer [`Self::offset_in`] for references from user-supplied graphs.
    /// External sources must be bound without a pre-existing clearance.
    /// Use level for general scalar fields.
    pub fn offset(self, mm: f64) -> Result<Self, Error> {
        match self.0.nodes.get(self.0.root as usize) {
            Some(Node::External { .. } | Node::Sphere { .. } | Node::Box { .. }) => self.level(mm),
            _ => Err(Error::Unsupported),
        }
    }
    /// Material in either operand.
    pub fn union(self, rhs: Self) -> Result<Self, Error> {
        self.combine(rhs, Node::Union)
    }
    /// Material common to both operands.
    pub fn intersection(self, rhs: Self) -> Result<Self, Error> {
        self.combine(rhs, Node::Intersection)
    }
    /// Remove the second operand from the first.
    pub fn difference(self, rhs: Self) -> Result<Self, Error> {
        self.combine(rhs, Node::Difference)
    }

    fn combine(mut self, rhs: Self, op: fn(Id, Id) -> Node) -> Result<Self, Error> {
        if self.0.nodes.len() + rhs.0.nodes.len() >= NODE_LIMIT {
            return Err(Error::Limit);
        }
        let shift = Id::try_from(self.0.nodes.len()).map_err(|_| Error::Limit)?;
        // Both graphs have already passed the backward-edge check. The
        // combined node budget bounds every addition below.
        for mut node in rhs.0.nodes {
            inputs(&mut node, |id| *id += shift);
            self.0.nodes.push(node);
        }
        self.0.root = self.append(op(self.0.root, rhs.0.root + shift))?;
        Ok(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ray::Ray;
    use scx_field::{Field, GraphBuilder, Interval};
    #[test]
    fn positioned_formula_inside_boolean_tree() -> Result<(), Error> {
        let mut b = GraphBuilder::new();
        let x = b.x()?;
        let square = b.mul(x, x)?;
        let one = b.constant(1.)?;
        let slab = b.sub(square, one)?;
        let slab = Solid::from_graph(b.finish(slab)?)?;
        assert_eq!(slab.clone().offset(0.1), Err(Error::Unsupported));
        let placed = slab.placed([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [2., 0., 0.])?;
        let ball = Solid::from_graph(Graph {
            nodes: vec![Node::Sphere {
                center: [0.; 3],
                radius: 4.,
            }],
            root: 0,
        })?;
        let cut = ball.clone().intersection(placed.clone())?;
        let refs = Registry::new();
        let restored = Solid::reopen(&cut.graph().to_bytes()?)?;
        let eval = restored.bind(&refs)?;
        assert_eq!(eval.sample([2., 0., 0.])?, -1.);
        assert_eq!(eval.gradient([2.5, 0., 0.])?, [1., 0., 0.]);
        let hits = Ray {
            origin: [0.; 3],
            direction: [1., 0., 0.],
        }
        .isolate(&eval, Interval { lo: 0., hi: 5. }, 1e-5, 1000)?;
        assert_eq!(hits.len(), 2);
        for (hit, t) in hits.iter().zip([1., 3.]) {
            assert!(hit.range.lo <= t && hit.range.hi >= t);
        }
        let difference = ball.clone().difference(placed.clone())?;
        assert!(difference.bind(&refs)?.sample([2., 0., 0.])? > 0.);
        assert!(ball.union(placed)?.bind(&refs)?.sample([2., 8., 0.])? < 0.);
        Ok(())
    }
}

#[cfg(test)]
mod revisions {
    use super::*;
    use crate::Cylinder;
    use scx_field::Field;

    fn external(revision: u64) -> Result<Solid, Error> {
        Solid::from_graph(Graph {
            nodes: vec![Node::External { id: 7, revision }],
            root: 0,
        })
    }

    #[test]
    fn stale_instances_migrate_atomically_after_round_trip() -> Result<(), Error> {
        let mut registry = Registry::new();
        let motor = Cylinder::new([0.; 3], 3., 7.)?;
        registry.insert(7, 1, motor, 0.)?;
        let a = external(1)?;
        let b = a
            .clone()
            .placed([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [10., 0., 0.])?;
        let both = a.offset_in(&registry, 0.25)?.union(b)?;
        let restored = Solid::reopen(&both.graph().to_bytes()?)?;
        let probe = [0., 3.5, 0.];
        assert_eq!(restored.bind(&registry)?.sample(probe)?, 0.25);
        registry.insert(7, 2, Cylinder::new([0.; 3], 4., 7.)?, 0.)?;
        assert!(matches!(restored.bind(&registry), Err(Error::Missing)));
        assert_eq!(restored.rebind(&registry, 7, 0, 2), Err(Error::Missing));
        assert_eq!(restored.rebind(&registry, 7, 2, 1), Err(Error::Invalid));
        let updated = restored.rebind(&registry, 7, 1, 2)?;
        assert_eq!(updated.bind(&registry)?.sample(probe)?, -0.75);
        assert_eq!(updated.bind(&registry)?.sample([10., 3.5, 0.])?, -0.5);
        assert_eq!(restored, both);
        Ok(())
    }

    #[test]
    fn unreachable_references_do_not_require_registration() -> Result<(), Error> {
        let formula = Solid::from_graph(Graph {
            nodes: vec![
                Node::External { id: 7, revision: 1 },
                Node::Constant(2.),
                Node::Neg(1),
            ],
            root: 2,
        })?;
        let registry = Registry::new();
        assert_eq!(formula.bind(&registry)?.sample([0.; 3])?, -2.);
        Ok(())
    }

    #[test]
    fn explicit_offset_cannot_double_an_implicit_keepout() -> Result<(), Error> {
        let mut registry = Registry::new();
        registry.insert(7, 1, Cylinder::new([0.; 3], 3., 7.)?, 0.25)?;
        let legacy = external(1)?;
        let restored = Solid::reopen(&legacy.graph().to_bytes()?)?;
        assert_eq!(restored.bind(&registry)?.sample([3.25, 0., 0.])?, 0.);
        assert_eq!(restored.offset_in(&registry, 0.25), Err(Error::Unsupported));
        assert!(registry.inside_keepout(7, 1, [3.125, 0., 0.])?);
        Ok(())
    }
}
