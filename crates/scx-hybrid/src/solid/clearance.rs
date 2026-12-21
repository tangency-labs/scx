// Written for solidcorex.
//! Symbolic clearance for untransformed difference cuts.
//! These implications concern the ideal field definition at points where
//! all operands are defined. They do not certify the accuracy of an import,
//! numerical nearest-point queries, manufactured parts or display triangles.
use super::{Error, Id, Node, Registry, Solid};

impl Solid {
    /// Infer a nonnegative lower bound in mm on the ideal signed distance
    /// from the requested raw external solid to every point where this
    /// definition is nonpositive. Requires the source's signed-distance
    /// contract, matching revision, units and frame. None means no evidence.
    /// Empty results can satisfy the implication vacuously.
    ///
    /// For max(stock, level - distance) <= 0 both operands are nonpositive,
    /// hence distance >= level. Intersection preserves either operand's
    /// guarantees. Union requires a guarantee in every branch. A transform
    /// can change the frame of a guarantee and stops inference.
    pub fn clearance_lower_bound(
        &self,
        registry: &Registry,
        id: u64,
        revision: u64,
    ) -> Result<Option<f64>, Error> {
        registry.raw(id, revision)?;
        // Validate all live dependencies before drawing a conclusion.
        self.bind(registry)?;
        let nodes = &self.0.nodes;
        let source = |i: Id| matches!(nodes.get(i as usize),Some(Node::External{id:k,revision:r}) if (*k,*r)==(id,revision));
        let cut = |i: Id| match nodes.get(i as usize) {
            Some(Node::Sub(raw, level)) if source(*raw) => match nodes.get(*level as usize) {
                Some(Node::Constant(x)) if *x >= 0. => Some(*x),
                _ => None,
            },
            _ if source(i) => Some(0.),
            _ => None,
        };
        let stronger = |a: Option<f64>, b: Option<f64>| match (a, b) {
            (Some(x), Some(y)) => Some(x.max(y)),
            _ => a.or(b),
        };
        let mut evidence = Vec::<Option<f64>>::with_capacity(nodes.len());
        for node in nodes {
            let get = |i: Id| evidence.get(i as usize).copied().flatten();
            let bound = match *node {
                Node::Difference(a, b) => stronger(get(a), cut(b)),
                Node::Intersection(a, b) => stronger(get(a), get(b)),
                Node::Union(a, b) => get(a).zip(get(b)).map(|(x, y)| x.min(y)),
                Node::Neg(a) => cut(a),
                _ => None,
            };
            evidence.push(bound);
        }
        evidence
            .get(self.0.root as usize)
            .copied()
            .ok_or(Error::Invalid)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Cylinder;
    use scx_field::Graph;
    #[test]
    fn compositional_clearance_is_revision_and_frame_scoped() -> Result<(), Error> {
        let mut refs = Registry::new();
        refs.insert(5, 1, Cylinder::new([0.; 3], 1., 2.)?, 0.)?;
        let stock = Solid::from_graph(Graph {
            nodes: vec![Node::Sphere {
                center: [0.; 3],
                radius: 4.,
            }],
            root: 0,
        })?;
        let tool = Solid::from_graph(Graph {
            nodes: vec![Node::External { id: 5, revision: 1 }],
            root: 0,
        })?;
        let cut = |g| stock.clone().difference(tool.clone().offset_in(&refs, g)?);
        let a = cut(0.25)?;
        let b = cut(0.5)?;
        let infer = |s: Solid| s.clearance_lower_bound(&refs, 5, 1);
        assert_eq!(infer(a.clone().union(b.clone())?)?, Some(0.25));
        assert_eq!(infer(a.clone().intersection(b)?)?, Some(0.5));
        assert_eq!(infer(a.clone().union(stock)?)?, None);
        assert_eq!(
            infer(
                a.clone()
                    .placed([[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]], [1., 0., 0.])?
            )?,
            None
        );
        refs.insert(5, 2, Cylinder::new([0.; 3], 1., 2.)?, 0.)?;
        assert_eq!(a.clearance_lower_bound(&refs, 5, 1), Err(Error::Missing));
        Ok(())
    }
}
