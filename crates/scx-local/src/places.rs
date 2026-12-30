// Written for solidcorex. Apache-2.0.
//! Where an operation puts the vertices it moves, asked one vertex at a time: a reader that needs
//! the ends of one edge looks those two up, whatever number of others have moved.

use std::collections::BTreeMap;

use scx_brep::VertexId;
use scx_num::vector3d::Point3;

/// The places of the vertices that move.
pub(crate) trait Placed {
    /// Where `v` goes; `None` where it stays.
    fn place(&self, v: VertexId) -> Option<Point3>;
}

impl Placed for BTreeMap<VertexId, Point3> {
    fn place(&self, v: VertexId) -> Option<Point3> {
        self.get(&v).copied()
    }
}

/// The places of the first, and the second's for a vertex the first does not move.
#[derive(Clone, Copy)]
pub(crate) struct Over<'a>(pub(crate) &'a dyn Placed, pub(crate) &'a dyn Placed);

impl Placed for Over<'_> {
    fn place(&self, v: VertexId) -> Option<Point3> {
        self.0.place(v).or_else(|| self.1.place(v))
    }
}
