// Written for solidcorex. Apache-2.0.
//! A straight touch item that leaves a shared vertex outside a face's corner (row `PF2077`).
//!
//! A cylinder's wall slid aslant is cut on its silhouette: the silhouette ruling's slid
//! plane and the slid bottom rim's wall (an oblique extrusion of the rim arc) are tangent
//! along the rim point's slide, a line through the bottom silhouette vertex `V`. On the
//! plane that line is the face's own edge; on the rim wall it lies outside the face, whose
//! corner at `V` is the wedge between the rim and the wall's section by the cylinder. The
//! line leaves that corner at an angle `theta` (about 19 degrees there), so its points at
//! `s` from `V` lie only about `s sin(theta)` outside the face: within the allowance `a`
//! out to `a / sin(theta)`, past [`super::kept`]'s radius `r_v`, and the touch search reads
//! the stretch as a touch. It is the vertex's: the faces meet nowhere else near `V`.
//!
//! **The hold.** For a line item through (within `r_v` of) a vertex `q` the faces share, with
//! claim `c`, and a face `k` of the pair whose boundary has exactly two edges ending at `q`:
//! on each side `w` of the item's foot of `q` that runs past `kept`'s radius, the first-order
//! departure `sigma0` is the least over the two rims of `sin` of the angle between `w` and
//! the rim's tangent leaving `q` (1 past a right angle), and `sigma = 3 sigma0 / 4` (room for
//! the rims' and the surface's bending). The proof is the face's own signed distance
//! ([`Pair::sd`], 1-Lipschitz with its slack, as the search reads it): at
//! `s_i = s_0 (1 + rho)^i`, `rho = sigma / 2`, from `s_0` (where `kept` stops holding) to
//! the hold's end, each sample is `sd + slack + c <= -sigma s_i`. Between two samples the
//! Lipschitz bound gives `sd <= -(sigma - rho) s_i`, so over the whole stretch every point
//! of the item lies outside face `k` by at least `gamma s`, `gamma = (sigma - rho) / (1 +
//! rho)`: its distance from the face grows away from `q` and it does not come back. The
//! hold's end is `2 (a + c) / gamma + a`, where the search, past it, reads the item at least
//! `2 (a + c)` outside the face and decides it; no tolerance is chosen. The hold's radius
//! (as [`super::held_below`] reads it) is that end plus `a`.
//!
//! **Held only so.** A line item, scored against both faces; a face with exactly two rims at
//! `q`; every sample proved, at most [`SAMPLES`] a side (a departure so shallow it needs more
//! is left to the search). The hold is the item's own: any other item, or an isolated point,
//! keeps `kept`'s radius, so a second touch near `q` is still found, and an item leaving
//! into the corner fails its first sample.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{Halt, Item, Pair, Target};

/// The most samples one side's proof may take (module doc).
const SAMPLES: usize = 64;

impl Pair<'_> {
    /// The hold of a line item leaving a shared vertex outside a face's corner (module doc):
    /// `(q, radius)` for the first vertex and face that prove it; `None` where none does.
    pub(super) fn wedge_hold(
        &self,
        it: &Item<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Point3, f64)>, Halt> {
        let Curve::Line(line) = it.curve else {
            return Ok(None);
        };
        if !matches!(it.target, Target::Both) {
            return Ok(None);
        }
        let (o, d) = (line.origin(), line.direction());
        let speed = d.length();
        let Some(u) = d.normalized() else {
            return Ok(None);
        };
        let u = u.as_vec();
        let (a, c) = (self.allowed, it.claim);
        for &(q, r) in &self.kept {
            // `kept` holds the points within `r - a` of `q`.
            let held = r - a;
            let along = (q - o).dot(u);
            let foot = o + u * along;
            let off = (foot - q).length();
            let s0 = held - off;
            let t_foot = along / speed;
            // The item runs this far past its foot on each side.
            let reach = [(it.s1 - t_foot) * speed, (t_foot - it.s0) * speed];
            if s0.is_nan() || s0 <= 0.0 || reach.iter().any(|x| x.is_nan() || *x <= -held) {
                continue;
            }
            for k in 0..2 {
                let Some(rims) = self.rims_at(k, q, held) else {
                    continue;
                };
                if let Some(radius) =
                    self.wedge_side(k, foot, u, rims, s0, reach, c, budget, stop)?
                {
                    return Ok(Some((q, radius)));
                }
            }
        }
        Ok(None)
    }

    /// The unit tangents of face `k`'s two boundary edges leaving `q` (an end within `held`
    /// of it); `None` unless there are exactly two.
    pub(super) fn rims_at(&self, k: usize, q: Point3, held: f64) -> Option<[Vec3; 2]> {
        let mut out = Vec::with_capacity(2);
        for b in self.bounds.get(k)? {
            for (t, side, sign) in [
                (b.over.min(), Approach::Above, 1.0),
                (b.over.max(), Approach::Below, -1.0),
            ] {
                if (b.curve.point(t) - q).length() <= held {
                    let jet = b.curve.jet::<1>(t, side);
                    out.push(jet.d[0].normalized()?.as_vec() * sign);
                }
            }
        }
        let [x, y] = out[..] else {
            return None;
        };
        Some([x, y])
    }

    /// The hold's radius for face `k` (module doc): each side of the item past `s0` proved
    /// outside the face out to the hold's end, or `None`.
    #[allow(clippy::too_many_arguments)]
    fn wedge_side(
        &self,
        k: usize,
        foot: Point3,
        u: Vec3,
        rims: [Vec3; 2],
        s0: f64,
        reach: [f64; 2],
        c: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        let a = self.allowed;
        // Each side's direction, departure and the end its proof must reach.
        let mut sides = Vec::with_capacity(2);
        for (w, reach) in [(u, reach[0]), (u * -1.0, reach[1])] {
            if reach <= s0 {
                continue;
            }
            let sin0 = rims
                .iter()
                .map(|t| {
                    let cos = w.dot(*t);
                    if cos <= 0.0 {
                        1.0
                    } else {
                        w.cross(*t).length()
                    }
                })
                .fold(1.0_f64, f64::min);
            let sigma = 0.75 * sin0;
            let rho = 0.5 * sigma;
            let gamma = (sigma - rho) / (1.0 + rho);
            if gamma.is_nan() || gamma <= 0.0 {
                return Ok(None);
            }
            sides.push((w, reach, sigma, rho, 2.0 * (a + c) / gamma + a));
        }
        let end = sides.iter().map(|x| x.4).fold(0.0_f64, f64::max);
        if sides.is_empty() || !end.is_finite() {
            return Ok(None);
        }
        for &(w, reach, sigma, rho, _) in &sides {
            let last = end.min(reach);
            let mut s = s0;
            for n in 0.. {
                if n >= SAMPLES {
                    return Ok(None);
                }
                stop.check().map_err(|_| Halt::Cancelled)?;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let (sd, gap, _) = self.sd(k, foot + w * s, budget, stop)?;
                let need = sd.hi + 2.0 * gap + c;
                if need.is_nan() || need > -sigma * s {
                    return Ok(None);
                }
                if s >= last {
                    break;
                }
                s = (s * (1.0 + rho)).min(last);
            }
        }
        Ok(Some(end + a))
    }
}
