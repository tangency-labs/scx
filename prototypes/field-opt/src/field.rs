// Written for solidcorex. Apache-2.0.
use crate::{HEIGHT, State, WIDTH};
use scx_field::{Error, Graph, GraphBuilder, Id, Node};

fn hat(b: &mut GraphBuilder, t: Id, i: usize, zero: Id, one: Id) -> Result<Id, Error> {
    let center = b.constant(i as f64 + 0.5)?;
    let d = b.sub(t, center)?;
    let d = b.abs(d)?;
    let value = b.sub(one, d)?;
    b.intersection(zero, value)
}

impl State {
    /// Bilinear reconstruction, extended by zero samples outside the grid.
    /// A negative value means density above 0.5 inside the 6 mm slab.
    /// Returns [`Error::Invalid`] unless the grid has exactly `WIDTH * HEIGHT` samples.
    pub fn graph(&self) -> Result<Graph, Error> {
        if self.density.len() != WIDTH * HEIGHT {
            return Err(Error::Invalid);
        }
        let mut b = GraphBuilder::new();
        let [x, y, z] = b.coordinates()?;
        let zero = b.constant(0.)?;
        let one = b.constant(1.)?;
        let xs = (0..WIDTH)
            .map(|i| hat(&mut b, x, i, zero, one))
            .collect::<Result<Vec<_>, _>>()?;
        let mut sum = zero;
        for (j, row) in self.density.as_chunks::<WIDTH>().0.iter().enumerate() {
            let mut line = zero;
            for (&r, &h) in row.iter().zip(&xs) {
                if r != 0. {
                    let c = b.constant(r)?;
                    let term = b.mul(h, c)?;
                    line = b.add(line, term)?;
                }
            }
            let hy = hat(&mut b, y, j, zero, one)?;
            let term = b.mul(hy, line)?;
            sum = b.add(sum, term)?;
        }
        plate(b, sum, z)
    }
}

/// Same contour and caps as State::graph, using a host-supplied scalar.
pub fn external_plate(id: u64, revision: u64) -> Result<Graph, Error> {
    let mut b = GraphBuilder::new();
    let z = b.z()?;
    let sum = b.push(Node::External { id, revision })?;
    plate(b, sum, z)
}

fn plate(mut b: GraphBuilder, sum: Id, z: Id) -> Result<Graph, Error> {
    let level = b.constant(0.5)?;
    let contour = b.sub(level, sum)?;
    let height = b.constant(6.)?;
    let top = b.sub(z, height)?;
    let bottom = b.neg(z)?;
    let slab = b.intersection(bottom, top)?;
    let root = b.intersection(slab, contour)?;
    b.finish(root)
}
