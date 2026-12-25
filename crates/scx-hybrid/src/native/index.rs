// Written for solidcorex. Apache-2.0.
//! Immutable face broad phase. A box covers the trimmed face and its
//! accuracy-expanded rim. No classification or inversion happens here.
use super::{
    Brep, BrepSolid, Budget, Error, Face, FaceId, Point3, Stop, closest_to_point, query_error,
};
use core::ops::ControlFlow::{Break, Continue};
use scx_algo::box_tree::BoxTree;
use scx_bodyq::Nearest;
use scx_num::extent3d::Extent3d;

pub(super) struct FaceIndex(BoxTree<Extent3d>);

impl FaceIndex {
    pub(super) fn new(body: &Brep) -> Option<Self> {
        if body.faces().len() <= 16 {
            return None;
        }
        // Same immutable iteration order as BrepSolid::faces. An unbounded
        // member disables pruning for the whole snapshot.
        let boxes = body
            .faces()
            .map(Face::bounding_box)
            .collect::<Option<Vec<_>>>()?;
        Some(Self(BoxTree::new(&boxes)))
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
                if b.separation_lower(p) > *best {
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
