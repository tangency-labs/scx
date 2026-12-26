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

pub(super) struct Search {
    pub(super) hit: Nearest,
    shortlist: Option<(Vec<FaceId>, f64)>,
}

impl Search {
    fn without_shortlist(hit: Nearest) -> Self {
        Self {
            hit,
            shortlist: None,
        }
    }

    // Every rejected box had separation strictly above the then-current
    // cutoff, which only decreases. Verification needs the larger radius
    // including the coincidence zone. If it doesn't fit, scan all faces.
    pub(super) fn verification_faces(&self, radius: Option<f64>) -> Option<&[FaceId]> {
        let (faces, cutoff) = self.shortlist.as_ref()?;
        (radius? <= *cutoff).then_some(faces)
    }
}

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
    ) -> Result<Search, Error> {
        // The kernel orders candidates by entity ID, preserving ties
        // independently of traversal order. Charge even analytic inversions.
        let solve = |faces: &[FaceId], budget: &mut Budget| {
            for _ in faces {
                scx_field::charge(budget, stop, 1)?;
            }
            closest_to_point(&self.body, faces, &[], p, budget, stop).map_err(query_error)
        };
        if let Some(index) = &self.index {
            let (mut faces, upper) = index.candidates(&self.faces, p, budget, stop)?;
            let hit = solve(&faces, budget)?;
            if faces.len() == self.faces.len() {
                return hit.map(Search::without_shortlist).ok_or(Error::Unknown);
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
                // Verification can stop at the first unresolved face.
                // Keep the same order as the full scan, including ties.
                let shortlist = (!h.exact).then(|| {
                    faces.sort_unstable();
                    (faces, upper)
                });
                return Ok(Search { hit: h, shortlist });
            }
        }
        solve(&self.faces, budget)?
            .map(Search::without_shortlist)
            .ok_or(Error::Unknown)
    }
}
