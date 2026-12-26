// Written for solidcorex. Apache-2.0.
use crate::{HEIGHT, State, WIDTH};
use scx_field::{Error, Graph, GraphBuilder, Id};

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
    pub fn graph(&self) -> Result<Graph, Error> {
        let mut b = GraphBuilder::new();
        let [x, y, z] = b.coordinates()?;
        let zero = b.constant(0.)?;
        let one = b.constant(1.)?;
        let xs = (0..WIDTH)
            .map(|i| hat(&mut b, x, i, zero, one))
            .collect::<Result<Vec<_>, _>>()?;
        let mut sum = zero;
        for (j, row) in self
            .density
            .as_chunks::<WIDTH>()
            .0
            .iter()
            .take(HEIGHT)
            .enumerate()
        {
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
        let level = b.constant(0.5)?;
        let contour = b.sub(level, sum)?;
        let height = b.constant(6.)?;
        let top = b.sub(z, height)?;
        let bottom = b.neg(z)?;
        let slab = b.intersection(bottom, top)?;
        let root = b.intersection(slab, contour)?;
        b.finish(root)
    }
}
