// Written for solidcorex. Apache-2.0.
use super::{Budget, Error, KnotVector, Net, NurbsSurface, Quilt, Stop, charge};
use scx_num::interval::Ivl;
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
        charge(budget, stop, (nx * ny) as u64)?;
        let projected = net.points().iter().copied().map(project).collect();
        let base = Net::new(nx, ny, projected).map_err(|_| Error::Defect)?;
        let base = NurbsSurface::new(knots(U), knots(V), base, None).map_err(|_| Error::Defect)?;
        self.close(base, budget, stop)
    }

    /// Enclose upward minus downward height over the common footprint, for
    /// both the source graphs and the fitted surfaces. This is a signed
    /// axial gap, not the shortest Euclidean distance. Either argument order
    /// gives the same enclosure. A nonpositive lower endpoint is inconclusive.
    ///
    /// For sheets from [`scx_field_mesh::sheet::height_sheet_pair`], the source
    /// check succeeds if the gap everywhere exceeds the sum of the two
    /// [`Sheet::bound`](scx_field_mesh::sheet::Sheet::bound) values. Each block
    /// covers at most two cells each way, all sharing a sample. On each sheet
    /// the block's heights lie within its bound of the height at that sample.
    /// Finer sampling can reduce those bounds. The fitted surfaces still need
    /// positive differences at every pair of corresponding controls.
    ///
    /// # Errors
    ///
    /// Opposite orientations and a shared height axis are required. Different
    /// transverse grids are unsupported. Arithmetic overflow, limited work
    /// or cancellation can also prevent a result.
    pub fn height_gap(&self, other: &Self, budget: &mut Budget, stop: &Stop) -> Result<Ivl, Error> {
        charge(budget, stop, 1)?;
        if self.axis != other.axis || self.upward == other.upward {
            return Err(Error::Invalid);
        }
        let (top, bottom) = if self.upward {
            (self, other)
        } else {
            (other, self)
        };
        let (a, b) = (top.surface.points(), bottom.surface.points());
        // Quilt's private constructor fixes degree, unit weights and knot
        // vectors from the dimensions. Equal transverse control coordinates
        // then give exactly the same projection of every knot rectangle.
        if a.nrows() != b.nrows() || a.ncols() != b.ncols() {
            return Err(Error::Unsupported);
        }
        // Matching transverse controls make the fitted height difference
        // a convex combination of corresponding coefficient differences.
        let mut gap: Option<Ivl> = None;
        for (&p, &q) in a.points().iter().zip(b.points()) {
            charge(budget, stop, 1)?;
            let [x, y, high] = self.axis.cyclic_to_last(p);
            let [u, v, low] = self.axis.cyclic_to_last(q);
            if x != u || y != v {
                return Err(Error::Unsupported);
            }
            let d = Ivl::from(high).sub_ulp(Ivl::from(low));
            if !d.is_finite() {
                return Err(Error::Unknown);
            }
            gap = Some(gap.map_or(d, |g| g.hull(d)));
        }
        // Independently enclose the source gap over every common physical
        // block. Its raw samples need not be in the same positions inside.
        for (&high, &low) in top
            .source_blocks
            .points()
            .iter()
            .zip(bottom.source_blocks.points())
        {
            charge(budget, stop, 1)?;
            let d = high.sub_ulp(low);
            if !d.is_finite() {
                return Err(Error::Unknown);
            }
            gap = Some(gap.map_or(d, |g| g.hull(d)));
        }
        gap.ok_or(Error::Defect)
    }

    /// Join two opposing graphs by four ruled walls on their common boundary.
    /// Returns this graph, the other graph and four walls in the same order
    /// as [`Self::panels_to`]. Every face points outward. Stitch and validate
    /// the resulting surfaces at document resolution.
    ///
    /// # Errors
    ///
    /// As for [`Self::height_gap`], plus unproved strict separation or a
    /// failed surface construction. There is no partial output.
    pub fn panels_between(
        &self,
        other: &Self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[NurbsSurface<3>; 6], Error> {
        if self.height_gap(other, budget, stop)?.lo <= 0. {
            return Err(Error::Unknown);
        }
        charge(budget, stop, other.surface.points().points().len() as u64)?;
        self.close(other.surface.clone(), budget, stop)
    }

    fn close(
        &self,
        base: NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[NurbsSurface<3>; 6], Error> {
        let top = &self.surface;
        let net = top.points();
        let (nx, ny) = (net.nrows(), net.ncols());
        let knots = |axis| top.knot_vector(axis).clone();
        let orient = |s: NurbsSurface<3>, swap: bool| if swap { s.swapped() } else { s };
        charge(budget, stop, (nx * ny) as u64)?;
        let graph = orient(top.clone(), !self.upward);
        let mut wall = |along: ParamAxis, fixed, reverse: bool| -> Result<_, Error> {
            let count = match along {
                U => nx,
                V => ny,
            };
            charge(budget, stop, 2 * count as u64)?;
            let mut row = Vec::with_capacity(2 * count);
            for i in 0..count {
                let (r, c) = match along {
                    U => (i, fixed),
                    V => (fixed, i),
                };
                let p = *net.get(r, c).ok_or(Error::Defect)?;
                let q = *base.points().get(r, c).ok_or(Error::Defect)?;
                row.extend([q, p]);
            }
            let points = Net::new(count, 2, row).map_err(|_| Error::Defect)?;
            let line = KnotVector::new(1, vec![0., 0., 1., 1.]).map_err(|_| Error::Defect)?;
            let s =
                NurbsSurface::new(knots(along), line, points, None).map_err(|_| Error::Defect)?;
            Ok(orient(s, reverse == self.upward))
        };
        // For an upward graph, +Y cross +Z gives +X and +X cross +Z gives -Y.
        let xm = wall(V, 0, true)?;
        let xp = wall(V, nx - 1, false)?;
        let ym = wall(U, 0, false)?;
        let yp = wall(U, ny - 1, true)?;
        let base = orient(base, self.upward);
        charge(budget, stop, 0)?;
        Ok([graph, base, xm, xp, ym, yp])
    }
}
