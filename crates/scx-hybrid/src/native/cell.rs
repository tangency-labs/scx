// Written for solidcorex. Apache-2.0.
//! Signed distance over an entire cell, independent of numerical witnesses.
mod patch;
use super::{
    Aabb, BrepSolid, Budget, Error, Extent3d, FaceId, Interval, Ivl, Length, NativeSolid, Point3,
    PointClass, Stop, classify_point, norm3_upper, query_error,
};
use patch::{edge_upper, on_wall};
use scx_field::charge;

/// Bounds over a closed box in the snapshot's local frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellReport {
    /// Closed interval of signed distance in mm, negative inside.
    pub range: Interval,
    /// Largest one-sided margin used to tighten the range. It includes the
    /// resolution and any recorded rim accuracy. A box-only result has
    /// no separable margin (`None`). Intersections can clip one or both
    /// ends, so never subtract the padding from the reported range.
    pub padding: Option<Length>,
}

// Nonnegative componentwise lower bounds. Keep any exact single-axis
// separation even when squaring underflows or overflows.
fn norm_lower([x, y, z]: [f64; 3]) -> f64 {
    let square = |a: f64| Ivl::from(a).mul_ulp(Ivl::from(a));
    let sum = square(x).add_ulp(square(y)).add_ulp(square(z));
    x.max(y).max(z).max(sum.sqrt_ulp().lo)
}

fn center(cell: Aabb) -> Point3 {
    let [a, b] = cell.corners();
    Point3::new(a.x.midpoint(b.x), a.y.midpoint(b.y), a.z.midpoint(b.z))
}

// Keep a short list in increasing gap order. A second face with the
// same box can have a much closer retained patch than the first one.
// The rest still contribute to the global gap and the ray tests.
type Candidates = [Option<(f64, FaceId)>; 4];

fn consider(best: &mut Candidates, delta: [Ivl; 3], id: FaceId) {
    let cutoff = best
        .last()
        .copied()
        .flatten()
        .map_or(f64::INFINITY, |(d, _)| d);
    let gap = nearer(cutoff, delta);
    if gap >= cutoff {
        return;
    }
    let mut next = (gap, id);
    for entry in best {
        match entry {
            None => {
                *entry = Some(next);
                break;
            }
            Some(old) if next < *old => core::mem::swap(old, &mut next),
            _ => {}
        }
    }
}

// Enclose all differences p - q for p in the cell and q in the
// accuracy-expanded box. Componentwise extrema require opposite corners.
fn differences(cell: Aabb, bounds: Extent3d) -> [Ivl; 3] {
    let [a, b] = cell.corners();
    let (l, h) = (bounds.min(), bounds.max());
    let axis = |lo: f64, hi: f64, min: f64, max: f64| {
        Ivl::new((lo - max).next_down(), (hi - min).next_up())
    };
    [
        axis(a.x, b.x, l.x, h.x),
        axis(a.y, b.y, l.y, h.y),
        axis(a.z, b.z, l.z, h.z),
    ]
}

// The Euclidean radius can only improve the bound if each coordinate
// span already does. Skip all other square roots.
fn tighten_radius(upper: &mut f64, delta: [Ivl; 3]) {
    let far = delta.map(Ivl::mag);
    if far.iter().all(|d| *d < *upper) {
        *upper = upper.min(norm3_upper(far));
    }
}

fn nearer(gap: f64, delta: [Ivl; 3]) -> f64 {
    let axes = delta.map(Ivl::mig);
    if axes.iter().all(|d| *d < gap) {
        gap.min(norm_lower(axes))
    } else {
        gap
    }
}

// The six coordinate half-rays, swept from all points of the cell.
// A face can meet one only if both transverse projections overlap.
fn blocked([x, y, z]: [Ivl; 3]) -> [bool; 6] {
    let transverse = |a: Ivl, b: Ivl| a.mig() == 0. && b.mig() == 0.;
    [
        transverse(y, z) && x.lo <= 0.,
        transverse(y, z) && x.hi >= 0.,
        transverse(z, x) && y.lo <= 0.,
        transverse(z, x) && y.hi >= 0.,
        transverse(x, y) && z.lo <= 0.,
        transverse(x, y) && z.hi >= 0.,
    ]
}

impl BrepSolid {
    /// Refine the default signed range for a local box on the stored
    /// body. Import, recognition and placement errors are excluded. No
    /// numerical distance is taken as a certificate.
    ///
    /// General solids with face boxes add one unit per face box and
    /// vertex. Up to four candidates cost one each plus one per rim use,
    /// with one more per use for an edge search on a missing projection.
    /// If no box meets the cell and the sign remains open, charge one
    /// unit plus a point classification. Exhaustion and cancellation
    /// discard the report. The default field query is unchanged.
    ///
    /// # Errors
    /// Invalid input, cancellation, exhausted work or kernel failure.
    /// An unproved procedural or sphere trim domain costs one unit and
    /// returns [`Error::Unsupported`].
    pub fn cell_report(
        &self,
        cell: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<CellReport, Error> {
        // The body box itself can omit part of a clipped face. Check
        // the same domain proof as the point reports before using it.
        if !self.report_domains {
            cell.validate()?;
            charge(budget, stop, 1)?;
            return Err(Error::Unsupported);
        }
        let mut report = CellReport {
            range: self.distance_range_with(cell, budget, stop)?,
            padding: self
                .primitive
                .as_ref()
                .map(|_| self.body.resolution().zone()),
        };
        if self.primitive.is_none()
            && let Some(boxes) = &self.boxes
        {
            self.refine_cell(cell, boxes, &mut report, budget, stop)?;
        }
        if report.range.lo > report.range.hi {
            return Err(Error::Defect);
        }
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(report)
    }

    fn refine_cell(
        &self,
        cell: Aabb,
        boxes: &[Extent3d],
        report: &mut CellReport,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Error> {
        // Every face and vertex box contains at least one point of the
        // boundary. Its farthest radius bounds |d| above. Every boundary
        // point belongs to some face box, so their least gap bounds |d|
        // below. The two smallest give a rival for every candidate.
        let mut upper = (-report.range.lo).max(report.range.hi);
        let mut best = [None; 4];
        let mut obstacles = [false; 6];
        for (&id, &bounds) in self.faces.iter().zip(boxes) {
            charge(budget, stop, 1)?;
            let delta = differences(cell, bounds);
            if report.range.lo < 0. && obstacles.contains(&false) {
                for (obstacle, hit) in obstacles.iter_mut().zip(blocked(delta)) {
                    *obstacle |= hit;
                }
            }
            tighten_radius(&mut upper, delta);
            consider(&mut best, delta, id);
        }
        let mut vertex_gap = f64::INFINITY;
        for vertex in self.body.vertices() {
            charge(budget, stop, 1)?;
            if let Some(bounds) = vertex.bounding_box() {
                let delta = differences(cell, bounds);
                vertex_gap = nearer(vertex_gap, delta);
                tighten_radius(&mut upper, delta);
            } else {
                vertex_gap = 0.;
            }
        }
        report.range.lo = report.range.lo.max(-upper);
        report.range.hi = report.range.hi.min(upper);
        let [first, second, ..] = best;
        let (lower, nearest) = first.ok_or(Error::Defect)?;
        for (gap, id) in best.into_iter().flatten() {
            if gap >= (-report.range.lo).max(report.range.hi) {
                break;
            }
            charge(budget, stop, 1)?;
            let other = if id == nearest {
                second.map_or(f64::INFINITY, |(d, _)| d)
            } else {
                lower
            };
            self.refine_face(cell, id, other.min(vertex_gap), report, budget, stop)?;
        }
        let range = &mut report.range;
        // A clear coordinate ray reaches infinity without meeting the
        // bounded solid. Otherwise a positive gap excludes all boundary
        // crossings in the connected cell. One definite region suffices.
        if range.lo >= 0. || obstacles.contains(&false) {
            range.lo = range.lo.max(lower);
        } else if range.hi <= 0. {
            range.hi = range.hi.min(-lower);
        } else if lower > 0. {
            charge(budget, stop, 1)?;
            match classify_point(&self.body, center(cell), budget, stop).map_err(query_error) {
                Ok(PointClass::In(id)) => {
                    if self.body.region(id).ok_or(Error::Defect)?.is_solid() {
                        range.hi = -lower;
                    } else {
                        range.lo = lower;
                    }
                }
                Ok(_) | Err(Error::Unsupported | Error::Unknown) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }

    fn refine_face(
        &self,
        cell: Aabb,
        id: FaceId,
        mut rival: f64,
        report: &mut CellReport,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Error> {
        let mut upper = (-report.range.lo).max(report.range.hi);
        let mut range = report.range;
        let face = self.body.face(id).ok_or(Error::Defect)?;

        for rim in face.uses() {
            charge(budget, stop, 1)?;
            let edge = rim.edge();
            // An actual seam can be used only by this face. Every
            // other rim is already excluded by another face's box.
            if (edge.fins().len() != 2 || !edge.fins().any(|f| f.face != id))
                && !on_wall(face, edge)
            {
                rival = rival.min(
                    edge.bounding_box()
                        .map_or(0., |b| norm_lower(differences(cell, b).map(Ivl::mig))),
                );
            }
        }
        let zone = self.body.resolution().zone().mm();
        let rim = face.rim_accuracy().map_or(0., |a| a.length().mm());
        let pad = Ivl::from(zone).add_ulp(Ivl::from(rim));
        if let Some(patch) = self.retained_patch(cell, face) {
            let d = patch.distance.add_ulp(Ivl::new(-pad.hi, pad.hi));
            upper = upper.min(d.mag());
            // One clear normal segment suffices. From any point,
            // follow the cell to the centre, then the centre's
            // normal segment to the face. Every support crossing
            // on this path is retained and no rival can intervene,
            // so the sign agrees with the support everywhere.
            // Rivals can reduce |d| but cannot take it below the
            // smallest support distance, bounded above at the centre.
            if Ivl::from(patch.center_upper).add_ulp(pad).hi < rival {
                range.lo = range.lo.max(d.lo);
                range.hi = range.hi.min(d.hi);
            }
        } else {
            for u in face.uses() {
                charge(budget, stop, 1)?;
                let edge = u.edge();
                if let Some(bounds) = edge.bounding_box()
                    && differences(cell, bounds).iter().all(|d| d.mig() < upper)
                    && let Some(r) = edge_upper(cell, edge)
                {
                    upper = upper.min(Ivl::from(r).add_ulp(pad).hi);
                }
            }
        }

        range.lo = range.lo.max(-upper);
        range.hi = range.hi.min(upper);
        if range != report.range {
            report.range = range;
            report.padding = Some(Length::from_mm(
                report.padding.map_or(pad.hi, |p| p.mm().max(pad.hi)),
            ));
        }
        Ok(())
    }
}
