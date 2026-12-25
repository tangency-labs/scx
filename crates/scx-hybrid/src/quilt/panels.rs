// Written for solidcorex. Apache-2.0.
use super::{Budget, Error, KnotVector, Net, NurbsSurface, Quilt, Stop, charge};
use scx_nurbs_surface::ParamAxis::{self, U, V};

impl Quilt {
    /// Close this graph to a constant height on the negative-field side.
    /// Returns six outward-oriented patches in graph, plane, -X, +X, -Y,
    /// +Y order in the local frame with height last. Output is in model
    /// coordinates. The four walls and plane are an explicit design choice.
    /// No claim about the field beyond the original chart is implied.
    ///
    /// Clamping exposes the outer control rows. Each wall copies one such
    /// row and linearly interpolates to its projection on the plane. Thus
    /// adjacent patches have identical boundary splines and opposite edge
    /// senses. Strict height separation keeps every vertical fibre nonempty.
    /// The caller still needs to stitch and validate at document resolution.
    ///
    /// # Errors
    ///
    /// Nonfinite plane height, separation not proved, failed construction,
    /// work exhausted or cancellation.
    pub fn panels_to(
        &self,
        plane: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[NurbsSurface<3>; 6], Error> {
        charge(budget, stop, 1)?;
        if !plane.is_finite() {
            return Err(Error::Invalid);
        }
        let [lo, hi] = self.heights;
        if (self.upward && plane >= lo) || (!self.upward && plane <= hi) {
            return Err(Error::Unknown);
        }
        let top = &self.surface;
        let net = top.points();
        let (nx, ny) = (net.nrows(), net.ncols());
        let knots = |axis| top.knot_vector(axis).clone();
        let project = |p| {
            let [x, y, _] = self.axis.cyclic_to_last(p);
            self.axis.cyclic_from_last([x, y, plane])
        };
        let orient = |s: NurbsSurface<3>, swap: bool| if swap { s.swapped() } else { s };
        charge(budget, stop, (nx * ny) as u64)?;
        let graph = orient(top.clone(), !self.upward);
        charge(budget, stop, (nx * ny) as u64)?;
        let projected = net.points().iter().copied().map(project).collect();
        let base = Net::new(nx, ny, projected).map_err(|_| Error::Defect)?;
        let base = NurbsSurface::new(knots(U), knots(V), base, None).map_err(|_| Error::Defect)?;
        let base = orient(base, self.upward);
        let mut wall = |along: ParamAxis, fixed, reverse: bool| -> Result<_, Error> {
            let count = match along {
                U => nx,
                V => ny,
            };
            charge(budget, stop, 2 * count as u64)?;
            let mut row = Vec::with_capacity(2 * count);
            for i in 0..count {
                let &p = match along {
                    U => net.get(i, fixed),
                    V => net.get(fixed, i),
                }
                .ok_or(Error::Defect)?;
                row.extend([project(p), p]);
            }
            let points = Net::new(count, 2, row).map_err(|_| Error::Defect)?;
            let line = KnotVector::new(1, vec![0., 0., 1., 1.]).map_err(|_| Error::Defect)?;
            let s =
                NurbsSurface::new(knots(along), line, points, None).map_err(|_| Error::Defect)?;
            Ok(orient(s, reverse == self.upward))
        };
        // For an upward graph, +Y cross +Z gives +X and +X cross +Z gives -Y.
        let sides = [
            graph,
            base,
            wall(V, 0, true)?,
            wall(V, nx - 1, false)?,
            wall(U, 0, false)?,
            wall(U, ny - 1, true)?,
        ];
        charge(budget, stop, 0)?;
        Ok(sides)
    }
}
