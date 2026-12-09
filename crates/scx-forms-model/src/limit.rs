// Written for solidcorex. Apache-2.0.
//! Limit positions and normals of a cage's controls (PF2556): the standard Catmull–Clark
//! limit stencils, with creases, corners and boundaries.
//!
//! The positions are the pin's stencils ([`smooth_limit`], [`crease_limit`], a corner's
//! control itself). The tangents are the standard masks: Halstead et al. 1993 for
//! a smooth control of any valence (the eigenvectors of the subdominant eigenvalue), the
//! across a crease sector the left eigenvector of the step's crease rules for that sector,
//! in closed form (derived below; for two faces it is the uniform B-spline cross tangent).
//! Biermann, Levin and Zorin's 2000 crease masks are not used: they belong to their modified
//! rules, and with the pin's standard rules they fail the level test on a three-face sector. Both are left eigenvectors of the step, so a
//! control's limit position and normal are the same read at any level (the tests check
//! this at every control of several cages).
//!
//! The stencils hold for a quad cage whose creases and corners are each smooth or permanent;
//! [`Cage::limit`] first refines a cage the levels it needs for that
//! ([`Cage::levels_to_stencils`]), which keeps every control at its index.

use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{Result, invalid};
use crate::model::{Cage, PERMANENT};
use crate::segment_direction;
use crate::subdivision::{crease_limit, smooth_limit};

const OP: &str = "cage::limit";

/// A control's point on the limit surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LimitPoint {
    /// The limit position.
    pub position: Point3,
    /// Two tangents spanning the limit tangent plane, not unit: along the first ring edge
    /// and the next (smooth); along the crease and across its first sector (crease); along
    /// the first sector's two edges (corner).
    pub tangents: [Vec3; 2],
    /// `tangents[0] x tangents[1]`, unit, on the side the faces' winding faces; `None` where
    /// the tangents are parallel (a degenerate cage). At a crease or corner the surface has
    /// one normal per sector; this is the first sector's (counter-clockwise from the first
    /// sharp edge in face order).
    pub normal: Option<Vec3>,
    /// How the control's stencil was chosen.
    pub rule: LimitRule,
}

/// The stencil a control takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LimitRule {
    /// No more than one sharp edge.
    Smooth,
    /// Two sharp edges (a boundary or a crease through the control).
    Crease,
    /// Three or more sharp edges, a permanent corner, or a control on two faces only.
    Corner,
}

/// The faces around one control, counter-clockwise: ring edge `j`'s far control is
/// `edges[j]`, and face `j` (between ring edges `j` and `j + 1`) has the far corner
/// `diagonals[j]`. A boundary ring has one more edge than faces.
struct Ring {
    edges: Vec<usize>,
    diagonals: Vec<usize>,
    closed: bool,
}

impl Ring {
    /// Rotate a closed ring so ring edge `start` comes first.
    fn rotate(&mut self, start: usize) {
        if self.closed {
            self.edges.rotate_left(start);
            self.diagonals.rotate_left(start);
        }
    }
}

/// One quad corner at a control: the controls after it, opposite it and before it.
#[derive(Clone, Copy)]
struct QuadCorner {
    next: usize,
    diagonal: usize,
    prev: usize,
}

fn rings(cage: &Cage) -> Result<Vec<Ring>> {
    let bad = |why| invalid(OP, why);
    let mut corners: Vec<BTreeMap<usize, QuadCorner>> = vec![BTreeMap::new(); cage.points.len()];
    let mut first: Vec<Option<usize>> = vec![None; cage.points.len()];
    for face in &cage.faces {
        let &[a, b, c, d] = face.as_slice() else {
            return Err(bad("limit stencils read a quad cage"));
        };
        for [v, next, diagonal, prev] in [[a, b, c, d], [b, c, d, a], [c, d, a, b], [d, a, b, c]] {
            let slot = corners
                .get_mut(v)
                .ok_or_else(|| bad("face names a missing control"))?;
            if slot
                .insert(
                    next,
                    QuadCorner {
                        next,
                        diagonal,
                        prev,
                    },
                )
                .is_some()
            {
                return Err(bad("inconsistent winding"));
            }
            let f = first
                .get_mut(v)
                .ok_or_else(|| bad("face names a missing control"))?;
            f.get_or_insert(next);
        }
    }
    corners
        .iter()
        .zip(first)
        .map(|(around, first)| {
            let first = first.ok_or_else(|| bad("a control on no face"))?;
            // A boundary ring starts at the edge no face has as its edge before the control.
            let start = around
                .values()
                .find(|c| !around.values().any(|o| o.prev == c.next))
                .map_or(first, |c| c.next);
            let mut ring = Ring {
                edges: vec![start],
                diagonals: Vec::new(),
                closed: false,
            };
            let mut at = start;
            while let Some(corner) = around.get(&at) {
                ring.diagonals.push(corner.diagonal);
                if corner.prev == start {
                    ring.closed = true;
                    break;
                }
                if ring.diagonals.len() > around.len() {
                    return Err(bad("disconnected control fan"));
                }
                ring.edges.push(corner.prev);
                at = corner.prev;
            }
            if ring.diagonals.len() != around.len() {
                return Err(bad("disconnected control fan"));
            }
            Ok(ring)
        })
        .collect()
}

impl Cage {
    /// The limit point of every control, in control order.
    ///
    /// # Errors
    ///
    /// As [`Cage::refine`] for the levels [`Cage::levels_to_stencils`] needs;
    /// [`crate::CageError::Invalid`] for a control on no face or a fan that is not one
    /// connected ring.
    pub fn limit(&self) -> Result<Vec<LimitPoint>> {
        let levels = self.levels_to_stencils()?;
        let refined;
        let cage = if levels == 0 {
            self
        } else {
            refined = self.refine_levels(levels)?;
            &refined
        };
        let inc = cage.incidence()?;
        let sharp = |a: usize, b: usize| {
            inc.lookup
                .get(&if a < b { [a, b] } else { [b, a] })
                .and_then(|&id| inc.edges.get(id))
                .is_some_and(|e| e.faces[1].is_none() || e.sharpness >= PERMANENT)
        };
        let corner = cage.corner_sharpness();
        let rings = rings(cage)?;
        self.points
            .iter()
            .enumerate()
            .zip(rings)
            .map(|((v, _), mut ring)| {
                let p = *cage.points.get(v).ok_or_else(|| invalid(OP, "control"))?;
                let at = |id: usize| {
                    cage.points
                        .get(id)
                        .copied()
                        .ok_or_else(|| invalid(OP, "control"))
                };
                let sharp_at: Vec<usize> = ring
                    .edges
                    .iter()
                    .enumerate()
                    .filter(|&(_, &q)| sharp(v, q))
                    .map(|(j, _)| j)
                    .collect();
                let faces = ring.diagonals.len();
                let rule = if corner.get(v).copied().unwrap_or(0.0) >= PERMANENT
                    || sharp_at.len() >= 3
                    || (ring.closed && faces == 2)
                {
                    LimitRule::Corner
                } else if sharp_at.len() == 2 {
                    LimitRule::Crease
                } else {
                    LimitRule::Smooth
                };
                if let Some(&s) = sharp_at.first() {
                    ring.rotate(s);
                }
                let edges = ring
                    .edges
                    .iter()
                    .map(|&q| at(q))
                    .collect::<Result<Vec<_>>>()?;
                let diagonals = ring
                    .diagonals
                    .iter()
                    .map(|&q| at(q))
                    .collect::<Result<Vec<_>>>()?;
                let (position, tangents) = match rule {
                    LimitRule::Corner => {
                        let e = |j: usize| edges.get(j).map_or(Vec3::ZERO, |&q| q - p);
                        (p, [e(0), e(1)])
                    }
                    LimitRule::Crease => {
                        let end = if ring.closed {
                            let [a, b] = [sharp_at.first(), sharp_at.get(1)]
                                .map(|j| j.copied().unwrap_or(0));
                            b - a
                        } else {
                            edges.len() - 1
                        };
                        let a = *edges.first().ok_or_else(|| invalid(OP, "ring"))?;
                        let b = *edges.get(end).ok_or_else(|| invalid(OP, "ring"))?;
                        (
                            crease_limit(p, [a, b]),
                            [(a - b) / 2.0, crease_across(p, &edges, &diagonals, end)],
                        )
                    }
                    LimitRule::Smooth => (
                        smooth_limit(p, edges.iter().copied(), diagonals.iter().copied(), faces),
                        smooth_tangents(p, &edges, &diagonals),
                    ),
                };
                let [t0, t1] = tangents;
                Ok(LimitPoint {
                    position,
                    tangents,
                    normal: segment_direction(t0.cross(t1)),
                    rule,
                })
            })
            .collect()
    }
}

/// The two limit tangents of a smooth control of valence `n` (Halstead et al.
/// 1993): `t0 = sum 4 cos(2 pi j / n) e_j + (cos(2 pi j / n) + cos(2 pi (j+1) / n)) f_j / (4
/// lambda - 1)`, `lambda` the subdominant eigenvalue, and `t1` the same rotated one ring
/// edge. Every weight sums to zero, so the sums are taken over `q - p`.
fn smooth_tangents(p: Point3, edges: &[Point3], diagonals: &[Point3]) -> [Vec3; 2] {
    let n = edges.len();
    #[expect(clippy::cast_precision_loss, reason = "a valence of at most 65")]
    let theta = TAU / n as f64;
    let (c, ch) = (fmath::cos(theta), fmath::cos(theta / 2.0));
    let lambda = 5.0 / 16.0 + (c + ch * (2.0 * (9.0 + c)).sqrt()) / 16.0;
    let face_scale = 1.0 / (4.0 * lambda - 1.0);
    #[expect(clippy::cast_precision_loss, reason = "a valence of at most 65")]
    let cos_at = |j: usize| fmath::cos(theta * (j % n) as f64);
    let tangent = |shift: usize| {
        let mut t = Vec3::ZERO;
        for (j, (e, f)) in edges.iter().zip(diagonals).enumerate() {
            let k = j + n - shift;
            t += (*e - p) * (4.0 * cos_at(k));
            t += (*f - p) * (face_scale * (cos_at(k) + cos_at(k + 1)));
        }
        t
    };
    [tangent(0), tangent(1)]
}

/// The tangent across a crease sector of `k` faces, from ring edge `0` to ring edge `k`: the
/// left eigenvector of the step on the sector's controls (`p`, ring edges `e_0..=e_k`, face
/// corners `f_0..k`) under the pin's crease rules (`p' = (6 p + e_0 + e_k) / 8`, crease edge
/// points at midpoints, the smooth rules inside).
///
/// With `theta = pi / k` and `s_j = sin(j theta)`, the eigenvector is `s_j` on the inner ring
/// edges and `b (s_j + s_{j+1})` on the faces, with `lambda^2 - (5 + cos theta) lambda / 8 +
/// 1/16 = 0` (the larger root), `b = 1 / (16 (lambda - 1/4))`, and on each crease edge
/// `(lambda b s_1 - sigma (1 + 2 b) / 8) / (lambda - 1/4)`, `sigma` the sum of the `s_j`; the
/// control's own weight makes the sum zero, so the sum is taken over `q - p`. For `k = 2` it
/// is the uniform B-spline cross tangent, `(4 e_1 - e_0 - e_2 + f_0 + f_1 - 4 p) / 6` up to
/// scale. One face (`lambda = 1/4`, double) takes the boundary curve's second difference,
/// `(e_0 + e_1) / 2 - p`.
fn crease_across(p: Point3, edges: &[Point3], diagonals: &[Point3], k: usize) -> Vec3 {
    let e = |j: usize| edges.get(j).map_or(Vec3::ZERO, |&q| q - p);
    let f = |j: usize| diagonals.get(j).map_or(Vec3::ZERO, |&q| q - p);
    if k <= 1 {
        return (e(0) + e(1)) / 2.0;
    }
    #[expect(clippy::cast_precision_loss, reason = "a fan of at most 64 faces")]
    let theta = PI / k as f64;
    #[expect(clippy::cast_precision_loss, reason = "a fan of at most 64 faces")]
    let sin_at = |j: usize| fmath::sin(theta * j as f64);
    let half = (5.0 + fmath::cos(theta)) / 16.0;
    let lambda = half + (half * half - 1.0 / 16.0).sqrt();
    let b = 1.0 / (16.0 * (lambda - 0.25));
    let sigma: f64 = (1..k).map(sin_at).sum();
    let crease = (lambda * b * sin_at(1) - sigma * (1.0 + 2.0 * b) / 8.0) / (lambda - 0.25);
    let mut t = (e(0) + e(k)) * crease;
    for j in 0..k {
        if j > 0 {
            t += e(j) * sin_at(j);
        }
        t += f(j) * (b * (sin_at(j) + sin_at(j + 1)));
    }
    t
}
