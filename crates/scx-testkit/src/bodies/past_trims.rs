// Written for solidcorex. Apache-2.0.
//! The area between a body's trims and its stored edges, worked out apart from the measure.

use scx_brep::{Brep, EdgeShape, UseGeom};
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

/// The midpoints an edge's use is summed over by [`past_trims`].
const STEPS: u32 = 4000;

/// How much larger the faces of `body` are up to their stored edges than up to their trims, to
/// first order in the gap: along each use the edge's offset from the pcurve's image, read along
/// the outward direction in the surface, summed over the midpoints of 4000 equal steps, the
/// image's speed by differences of its points. A closed form of a trimmed face and this together
/// are its area up to the edges as stored (row `PF7143`). It is no bound: a gap `w` wide leaves
/// out terms of size `w^2` times the curvature and the length.
#[must_use]
pub fn past_trims(body: &Brep) -> f64 {
    past_trims_over(body, STEPS)
}

/// [`past_trims`] over `steps` steps for each use, to see that the sum has settled.
#[must_use]
pub fn past_trims_over(body: &Brep, steps: u32) -> f64 {
    let mut sum = 0.0;
    for face in body.faces() {
        let surface = face.surface();
        for u in face.loops().flat_map(|l| l.uses().collect::<Vec<_>>()) {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: edge, .. }) =
                (u.geom(), u.edge().shape())
            else {
                continue;
            };
            let (lo, step) = (
                interval.min(),
                (interval.max() - interval.min()) / f64::from(steps),
            );
            let on = |t: f64| surface.point(curve.point(t));
            let mut along = 0.0;
            for i in 0..steps {
                let t = lo + (f64::from(i) + 0.5) * step;
                let run: Vec3 = on(t + 0.25 * step) - on(t - 0.25 * step);
                let Some(n) = surface.normal(curve.point(t), [Approach::Above; 2]) else {
                    continue;
                };
                along += 2.0 * (edge.point(t) - on(t)).dot(run.cross(n.as_vec()));
            }
            sum += match u.sense() {
                Sense::Forward => along,
                Sense::Reversed => -along,
            };
        }
    }
    sum
}
