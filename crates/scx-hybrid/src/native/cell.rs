// Written for solidcorex. Apache-2.0.
//! Signed distance over an entire cell, independent of numerical witnesses.
mod patch;
use super::{
    Aabb, BrepSolid, Budget, Error, Extent3d, Interval, Ivl, NativeSolid, Stop, norm3_upper,
};
use patch::{edge_upper, on_wall};
use scx_field::charge;

/// Bounds over a closed box in the snapshot's local frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CellReport {
    /// Closed interval of signed distance in mm, negative inside.
    pub range: Interval,
    /// True proves the width is at most the Euclidean diagonal of the box.
    /// False leaves that comparison undecided, including rounding ties.
    pub within_diagonal: bool,
}

// Nonnegative componentwise lower bounds. Keep any exact single-axis
// separation even when squaring underflows or overflows.
fn norm_lower([x, y, z]: [f64; 3]) -> f64 {
    let square = |a: f64| Ivl::from(a).mul_ulp(Ivl::from(a));
    let sum = square(x).add_ulp(square(y)).add_ulp(square(z));
    x.max(y).max(z).max(sum.sqrt_ulp().lo)
}

fn diagonal_lower(cell: Aabb) -> f64 {
    let [a, b, c] = cell.min;
    let [x, y, z] = cell.max;
    let width = |max, min| Ivl::difference(max, min).lo.max(0.);
    norm_lower([width(x, a), width(y, b), width(z, c)])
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
    /// Refine the default range over a local box. The report always
    /// encloses the stored body's signed distances, even when it cannot
    /// establish the diagonal target. It excludes import, recognition and
    /// placement errors. No numerical distance is taken as a certificate.
    ///
    /// Charges the usual enclosure. General solids with face boxes add
    /// one unit per face box and per vertex, and can check the nearest
    /// box's face for one more unit per rim use, plus one per use for
    /// a rim search if its projection is unproved. Exhaustion and cancellation
    /// discard the report. The default field query is unchanged.
    pub fn cell_report(
        &self,
        cell: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<CellReport, Error> {
        let mut range = self.distance_range_with(cell, budget, stop)?;
        if self.primitive.is_none()
            && let Some(boxes) = &self.boxes
        {
            self.refine_cell(cell, boxes, &mut range, budget, stop)?;
        }
        if range.lo > range.hi {
            return Err(Error::Defect);
        }
        let width = Ivl::difference(range.hi, range.lo);
        let within_diagonal = width.is_finite() && width.hi <= diagonal_lower(cell);
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(CellReport {
            range,
            within_diagonal,
        })
    }

    fn refine_cell(
        &self,
        cell: Aabb,
        boxes: &[Extent3d],
        range: &mut Interval,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Error> {
        // Every face and vertex box contains at least one point of the
        // boundary. Its farthest radius bounds |d| above. Every boundary
        // point belongs to some face box, so the minimum gap bounds |d|
        // below. Track the runner-up to exclude all but one entire face.
        let mut upper = (-range.lo).max(range.hi);
        let mut lower = f64::INFINITY;
        let mut other = f64::INFINITY;
        let mut first = None;
        let mut obstacles = [false; 6];
        for (&id, &bounds) in self.faces.iter().zip(boxes) {
            charge(budget, stop, 1)?;
            let delta = differences(cell, bounds);
            if range.lo < 0. && obstacles.contains(&false) {
                for (obstacle, hit) in obstacles.iter_mut().zip(blocked(delta)) {
                    *obstacle |= hit;
                }
            }
            tighten_radius(&mut upper, delta);
            let gap = nearer(other, delta);
            if gap < lower {
                other = lower;
                lower = gap;
                first = Some(id);
            } else {
                other = other.min(gap);
            }
        }
        for vertex in self.body.vertices() {
            charge(budget, stop, 1)?;
            if let Some(bounds) = vertex.bounding_box() {
                let delta = differences(cell, bounds);
                other = nearer(other, delta);
                tighten_radius(&mut upper, delta);
            } else {
                other = 0.;
            }
        }
        if let Some(id) = first {
            let face = self.body.face(id).ok_or(Error::Defect)?;
            let mut rival = other;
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
        }
        range.lo = range.lo.max(-upper);
        range.hi = range.hi.min(upper);
        // A clear coordinate ray reaches infinity without meeting the
        // bounded solid. A blocked ray proves nothing about membership.
        if range.lo >= 0. || obstacles.contains(&false) {
            range.lo = range.lo.max(lower);
        }
        Ok(())
    }
}
