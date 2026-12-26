// Written for solidcorex. Apache-2.0.
//! Immutable face broad phase. A box covers the trimmed face, its edges and
//! their end vertices. No classification or inversion happens here.
use super::{BrepSolid, Budget, Error, Face, FaceId, Point3, Stop, closest_to_point, query_error};
use core::ops::ControlFlow::{Break, Continue};
use scx_algo::box_tree::BoxTree;
use scx_bodyq::Nearest;
use scx_num::extent3d::Extent3d;

/// A box holding every place the nearest-point search can return for `face`, or `None` where
/// one of its parts has no box.
///
/// The search returns points of the edges and the end vertices themselves. A finished body lets
/// a vertex stand off a face by the face's, the edge's and its own reach added up, while
/// [`Face::bounding_box`] is grown by the largest of them alone.
pub(super) fn cover(face: Face<'_>) -> Option<Extent3d> {
    let mut all = face.bounding_box()?;
    for use_ in face.uses() {
        let edge = use_.edge();
        all = all.union(edge.bounding_box()?);
        all = all.union(edge.start().bounding_box()?);
        all = all.union(edge.end().bounding_box()?);
    }
    Some(all)
}

/// A bound on the rounding of one computed distance between places in `bx` and `p`.
fn slack(bx: &Extent3d, p: Point3) -> f64 {
    let ends = [bx.min(), bx.max(), p].map(Point3::to_array);
    let most = ends.iter().flatten().fold(0_f64, |m, x| m.max(x.abs()));
    most * scx_num::certified::gamma(64)
}

pub(super) struct FaceIndex(BoxTree<Extent3d>);

impl FaceIndex {
    pub(super) fn new(boxes: &[Extent3d]) -> Option<Self> {
        if boxes.len() <= 16 {
            return None;
        }
        Some(Self(BoxTree::new(boxes)))
    }

    fn candidates(
        &self,
        ids: &[FaceId],
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<FaceId>, f64), Error> {
        let mut faces = Vec::new();
        let mut upper = f64::INFINITY;
        let result = self.0.visit_pruned(
            &mut upper,
            |a, b| a.min_distance_to_point(p) > b.min_distance_to_point(p),
            |best, b| {
                if let Err(e) = scx_field::charge(budget, stop, 1) {
                    return Break(e);
                }
                // The full scan compares computed distances, which far from the
                // origin may round below the box's gap. Skip a face only where
                // that cannot make it win, tie or cost the witness its flag.
                if b.separation_lower(p) - slack(b, p) > *best {
                    return Continue(false);
                }
                // Each nonempty node encloses at least one boundary point.
                // Its farthest corner bounds the nearest distance from above.
                *best = best.min(b.radius_upper(p));
                Continue(true)
            },
            |_, i| {
                let Some(&id) = ids.get(i) else {
                    return Break(Error::Defect);
                };
                faces.push(id);
                Continue(())
            },
        );
        match result {
            Break(e) => Err(e),
            Continue(()) => Ok((faces, upper)),
        }
    }
}

impl BrepSolid {
    pub(super) fn nearest(
        &self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Nearest, Error> {
        // The kernel orders candidates by entity ID, preserving ties
        // independently of traversal order. Charge even analytic inversions.
        let solve = |faces: &[FaceId], budget: &mut Budget| {
            for _ in faces {
                scx_field::charge(budget, stop, 1)?;
            }
            closest_to_point(&self.body, faces, &[], p, budget, stop).map_err(query_error)
        };
        if let Some(index) = &self.index {
            let (faces, upper) = index.candidates(&self.faces, p, budget, stop)?;
            let hit = solve(&faces, budget)?;
            if faces.len() == self.faces.len() {
                return hit.ok_or(Error::Unknown);
            }
            // A trim inversion may produce only a distant upper estimate.
            // Use the shortlist only when the returned witness itself
            // excludes all omitted boxes. Otherwise retry on the same budget.
            // perf: such a query pays for the shortlist and the full scan.
            // Its answer is the full scan's.
            if let Some(h) = hit
                && h.distance.mm() <= upper
                && Extent3d::from_point(h.point).is_some_and(|b| b.radius_upper(p) <= upper)
            {
                return Ok(h);
            }
        }
        solve(&self.faces, budget)?.ok_or(Error::Unknown)
    }
}
