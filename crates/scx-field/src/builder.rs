// Written for solidcorex.
//! Checked append-only graph construction.
mod modeling;
use crate::{Error, Graph, Id, NODE_LIMIT, Node, validate_node};

/// Build a field in evaluation order. Reuse returned IDs for shared subexpressions.
/// IDs are local indices. Do not mix them between builders.
///
/// Every insertion checks its parameters and requires existing operands. Failure
/// leaves the builder unchanged. The maximum size is [`NODE_LIMIT`]. Runtime
/// domains (such as nonnegative arguments to square root) depend on the query
/// point and cannot in general be checked here.
///
/// Build a unit cylinder around the local Z axis.
///
/// ```
/// use scx_field::{GraphBuilder, Error};
/// # fn main() -> Result<(), Error> {
/// let mut b = GraphBuilder::new();
/// let x = b.x()?;
/// let y = b.y()?;
/// let xx = b.mul(x, x)?;
/// let yy = b.mul(y, y)?;
/// let squared = b.add(xx, yy)?;
/// let radial = b.sqrt(squared)?;
/// let radius = b.constant(1.0)?;
/// let surface = b.sub(radial, radius)?;
/// let graph = b.finish(surface)?;
/// assert_eq!(graph.root, surface);
/// # Ok(())
/// # }
/// ```
#[derive(Default, Debug)]
pub struct GraphBuilder {
    nodes: Vec<Node>,
}

impl GraphBuilder {
    /// Begin an empty graph.
    pub fn new() -> Self {
        Self::default()
    }

    /// Append any node, including analytic primitives and external references.
    pub fn push(&mut self, node: Node) -> Result<Id, Error> {
        let index = self.nodes.len();
        if index >= NODE_LIMIT {
            return Err(Error::Limit);
        }
        validate_node(&node, index)?;
        let id = Id::try_from(index).map_err(|_| Error::Limit)?;
        self.nodes.push(node);
        Ok(id)
    }

    /// Choose an existing root, preserving all IDs, including unreachable nodes.
    pub fn finish(self, root: Id) -> Result<Graph, Error> {
        if root as usize >= self.nodes.len() {
            return Err(Error::Invalid);
        }
        Ok(Graph {
            nodes: self.nodes,
            root,
        })
    }

    /// Local X coordinate in mm.
    pub fn x(&mut self) -> Result<Id, Error> {
        self.push(Node::X)
    }

    /// Local Y coordinate in mm.
    pub fn y(&mut self) -> Result<Id, Error> {
        self.push(Node::Y)
    }

    /// Local Z coordinate in mm.
    pub fn z(&mut self) -> Result<Id, Error> {
        self.push(Node::Z)
    }

    /// Finite scalar.
    pub fn constant(&mut self, value: f64) -> Result<Id, Error> {
        self.push(Node::Constant(value))
    }

    /// Sum.
    pub fn add(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Add(a, b))
    }

    /// Arithmetic subtraction, distinct from set difference.
    pub fn sub(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Sub(a, b))
    }

    /// Product.
    pub fn mul(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Mul(a, b))
    }

    /// Quotient.
    pub fn div(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Div(a, b))
    }

    /// Additive inverse.
    pub fn neg(&mut self, a: Id) -> Result<Id, Error> {
        self.push(Node::Neg(a))
    }

    /// Absolute value.
    pub fn abs(&mut self, a: Id) -> Result<Id, Error> {
        self.push(Node::Abs(a))
    }

    /// Nonnegative square root.
    pub fn sqrt(&mut self, a: Id) -> Result<Id, Error> {
        self.push(Node::Sqrt(a))
    }

    /// Sine of an angle in radians.
    pub fn sin(&mut self, a: Id) -> Result<Id, Error> {
        self.push(Node::Sin(a))
    }

    /// Cosine of an angle in radians.
    pub fn cos(&mut self, a: Id) -> Result<Id, Error> {
        self.push(Node::Cos(a))
    }

    /// Pointwise minimum.
    pub fn union(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Union(a, b))
    }

    /// Pointwise maximum.
    pub fn intersection(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Intersection(a, b))
    }

    /// Maximum of a and negated b.
    pub fn difference(&mut self, a: Id, b: Id) -> Result<Id, Error> {
        self.push(Node::Difference(a, b))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejected_insertions_leave_ids_stable() -> Result<(), Error> {
        let mut b = GraphBuilder::new();
        assert_eq!(b.constant(f64::NAN), Err(Error::Invalid));
        let x = b.x()?;
        assert_eq!(x, 0);
        assert_eq!(b.add(x, 1), Err(Error::Invalid));
        assert_eq!(b.sin(Id::MAX), Err(Error::Invalid));
        let square = b.mul(x, x)?;
        assert_eq!(square, 1);
        let graph = b.finish(square)?;
        assert_eq!(graph.nodes, [Node::X, Node::Mul(0, 0)]);
        assert_eq!(Graph::from_bytes(&graph.to_bytes()?)?, graph);
        Ok(())
    }

    #[test]
    fn root_and_capacity_are_checked() -> Result<(), Error> {
        assert_eq!(GraphBuilder::new().finish(0), Err(Error::Invalid));
        let mut b = GraphBuilder::new();
        let root = b.z()?;
        let mut id = root;
        for _ in 1..NODE_LIMIT {
            id = b.neg(id)?;
        }
        assert_eq!(b.neg(id), Err(Error::Limit));
        let graph = b.finish(root)?;
        assert_eq!(graph.nodes.len(), NODE_LIMIT);
        graph.validate()
    }
}
