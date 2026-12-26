// Written for solidcorex. Apache-2.0.
//! Two faces collapsed to a vertex they share, either side of a plane through it (row `PF7206`; the
//! `cross` module doc, "Corners decided first").
//!
//! A loft drawn down to one point between its sections is two lobes that meet at a vertex and
//! nowhere else. A face of one lobe and a face of the other are both collapsed to the vertex
//! and leave it to opposite sides of a plane through it. They have no common tangent plane
//! there and no common direction, so neither the corner ball nor the `cusp` reading applies,
//! and the intersector, asked, finds the vertex along the whole of both collapsed sides.
//!
//! **The reading.** `V` is the vertex, `e` a fixed vector, `h(P) = e . (P - V)`. On each face
//! `s` is the radial parameter, inward from the collapsed side (`s = 0`), and `t` runs along
//! it. Let `|S(0, t) - V| <= d` over the whole side, so `|h(S(0, t))| <= d |e|`, and let
//! `e . S_s > 0` over `[0, depth]` and every `t` of the face's box. `h` then grows from the
//! side inward, so `h >= -d |e|` over that region. Let `|S_s| <= K e . S_s` there too. By
//! integration from the side,
//! `|S(s, t) - V| <= d + K (h(S(s, t)) + d |e|)`: a point that is not high is near `V`.
//!
//! The second face is read with `-e`, so its region lies at `h <= d' |e|`. Points of the two
//! regions within `g` of each other (the faces' accuracies together) have
//! `h <= d' |e| + g |e|` on the first face, which puts that point within
//! `d + K |e| (d + d' + g)` of `V`; likewise on the second. Where both bounds are within the
//! room (the allowance less the faces' accuracy) every common point of the regions is the
//! vertex, and their product is taken out of the asks. Each region against the rest of the
//! other face stays asked, so a face that comes back to the other elsewhere is still found.
//! This answers the exact crossing question only: it gives no clearance at the vertex.
//!
//! **The direction.** `e` is chosen from the faces' radial partials at [`SAMPLES`] places of
//! each collapsed side: of the first's unit directions and the second's turned round, the unit
//! vector whose least product with them is largest ([`parting`]). Two walls of one thin cone
//! either side of its axis are parted by little more than the cone's width, and it is found for
//! them as for two lobes. It is a choice and proves nothing: the two signs above are proved over
//! cells with `e` as it stands.
// perf: at a vertex two faces are both collapsed to, with no shared edge into it: the sampled
// partials, then the cells of each region, one unit of the budget each.

use scx_brep::{Face, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::cusp::{Open, PoleSide, dot, pole_side, tick};

/// How many places along each collapsed side the direction is chosen from.
const SAMPLES: u32 = 9;

/// How many cells of one region are read at most.
const CELLS: usize = 1024;

/// How many times a region's depth is halved at most until the face rises over all of it.
const HALVINGS: usize = 12;

/// One face at the vertex.
struct Side<'s> {
    s: &'s Surface,
    pole: PoleSide,
    /// How far the collapsed side lies from the vertex at most.
    off: f64,
}

impl<'s> Side<'s> {
    /// `None` where the face is not collapsed to the vertex along a side of its box, where its
    /// radial axis is periodic, or where the side is not enclosed.
    fn new(
        f: Face<'_>,
        s: &'s Surface,
        uv: Extent2d,
        vertex: VertexId,
        at: Point3,
    ) -> Option<Self> {
        if let Surface::Nurbs(n) = s
            && let Some(pole) = pole_side(f, uv, vertex)
            && n.period(pole.radial).is_none()
        {
            let b = s.box_over(pole.uv((0.0, 0.0), pole.along)?)?;
            let far = |lo: f64, hi: f64, x: f64| (Ivl::new(lo, hi) - Ivl::new(x, x)).mag();
            let off = norm3_upper([
                far(b.min().x, b.max().x, at.x),
                far(b.min().y, b.max().y, at.y),
                far(b.min().z, b.max().z, at.z),
            ]);
            return off.is_finite().then_some(Self { s, pole, off });
        }
        None
    }

    /// The radial partial, inward, over a cell; `Ok(None)` where it is not enclosed.
    fn radial(
        &self,
        s: (f64, f64),
        t: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec3<Ivl>>, Open> {
        tick(budget, stop)?;
        Ok(self
            .pole
            .uv(s, t)
            .and_then(|uv| self.s.jet_over(uv))
            .map(|j| self.pole.inward_of(&j)))
    }

    /// The unit radial directions at the vertex, at places evenly spread along the side.
    fn directions(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<Vec<[f64; 3]>>, Open> {
        let (t0, t1) = self.pole.along;
        let mut out = Vec::new();
        for i in 0..SAMPLES {
            let t = (t0 + (t1 - t0) * f64::from(i) / f64::from(SAMPLES - 1)).clamp(t0, t1);
            let Some(d) = self.radial((0.0, 0.0), (t, t), budget, stop)? else {
                return Ok(None);
            };
            let d = [d.x.mid(), d.y.mid(), d.z.mid()];
            let len = inner(d, d).sqrt();
            if !(len.is_finite() && len > 0.0) {
                return Ok(None);
            }
            out.push(d.map(|x| x / len));
        }
        Ok(Some(out))
    }

    /// Whether `e . S_s > 0` and `|S_s| <= k e . S_s` over the region to `depth`, cell by cell.
    fn rises(
        &self,
        e: [f64; 3],
        k: f64,
        depth: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Open> {
        let mut cells = vec![((0.0, depth), self.pole.along, false)];
        let mut read = 0;
        while let Some((s, t, across)) = cells.pop() {
            read += 1;
            if read > CELLS {
                return Ok(false);
            }
            let Some(d) = self.radial(s, t, budget, stop)? else {
                return Ok(false);
            };
            let up = dot(e, d);
            // No cell of this one's can be proved: its rise is below 0, or too slow, throughout.
            if up.hi <= 0.0 {
                return Ok(false);
            }
            let size = norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]);
            if up.lo > 0.0 && size <= (Ivl::new(k, k) * Ivl::new(up.lo, up.lo)).lo {
                continue;
            }
            let (lo, hi) = if across { s } else { t };
            let mid = 0.5 * (lo + hi);
            if !(lo < mid && mid < hi) {
                return Ok(false);
            }
            for half in [(lo, mid), (mid, hi)] {
                cells.push(if across {
                    (half, t, false)
                } else {
                    (s, half, true)
                });
            }
        }
        Ok(true)
    }

    /// The face's region: the deepest of its box halved toward the side over which it rises
    /// ([`Side::rises`]). `Ok(None)` where it does not at the side itself, or at no depth tried.
    fn region(
        &self,
        e: [f64; 3],
        k: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Extent2d>, Open> {
        if !self.rises(e, k, 0.0, budget, stop)? {
            return Ok(None);
        }
        let mut depth = self.pole.depth;
        for _ in 0..=HALVINGS {
            if self.rises(e, k, depth, budget, stop)? {
                return Ok(self.pole.uv((0.0, depth), self.pole.along));
            }
            depth *= 0.5;
        }
        Ok(None)
    }
}

fn inner(a: [f64; 3], b: [f64; 3]) -> f64 {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    a0 * b0 + a1 * b1 + a2 * b2
}

fn cross([a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> [f64; 3] {
    [a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0]
}

fn minus([a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]) -> [f64; 3] {
    [a0 - b0, a1 - b1, a2 - b2]
}

/// The unit vector whose least product with `dirs` is largest; `None` where that is not above 0.
/// It points at the hull's nearest point to 0, which is a corner of it, or on a side or a face:
/// so it is one of them, their way from 0, or square to two or three.
// perf: each of the 987 candidates against the 18 directions, about 1e5 multiplications.
fn parting(dirs: &[[f64; 3]]) -> Option<[f64; 3]> {
    let mut best: Option<(f64, [f64; 3])> = None;
    let mut ask = |x: [f64; 3]| {
        let len = inner(x, x).sqrt();
        if !(len.is_finite() && len > 0.0) {
            return;
        }
        let x = x.map(|v| v / len);
        let least = dirs
            .iter()
            .map(|&d| inner(d, x))
            .fold(f64::INFINITY, f64::min);
        if least > best.map_or(0.0, |(b, _)| b) {
            best = Some((least, x));
        }
    };
    for (i, &a) in dirs.iter().enumerate() {
        ask(a);
        for (j, &b) in dirs.iter().enumerate().skip(i + 1) {
            // Square to the side from `a` to `b`, in the plane of the two.
            let side = minus(b, a);
            ask(cross(side, cross(a, b)));
            for &c in dirs.iter().skip(j + 1) {
                let square = cross(side, minus(c, a));
                ask(square);
                ask(square.map(|v| -v));
            }
        }
    }
    best.map(|(_, x)| x)
}

/// The regions of the two faces about `at` whose only common point is the vertex (module doc);
/// `Ok(None)` where the faces are not collapsed to it on opposite sides, or it is not proved.
pub(super) fn taken(
    faces: [(Face<'_>, Extent2d); 2],
    vertex: VertexId,
    at: Point3,
    accs: [f64; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Extent2d; 2]>, Open> {
    let [a, b] = faces.map(|(f, uv)| Side::new(f, f.surface(), uv, vertex, at));
    let (Some(a), Some(b)) = (a, b) else {
        return Ok(None);
    };
    regions([&a, &b], accs, allowed, budget, stop)
}

/// [`taken`] of the two sides.
fn regions(
    [a, b]: [&Side<'_>; 2],
    accs: [f64; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Extent2d; 2]>, Open> {
    let (Some(mut dirs), Some(back)) = (a.directions(budget, stop)?, b.directions(budget, stop)?)
    else {
        return Ok(None);
    };
    dirs.extend(back.into_iter().map(|d| d.map(|x| -x)));
    let Some(e) = parting(&dirs) else {
        return Ok(None);
    };
    let [acc_a, acc_b] = accs;
    // `d + K |e| (d + d' + g) <= room`, solved for each face's `K`, rounded down.
    let iv = |x: f64| Ivl::new(x, x);
    let room = iv(allowed) - iv(acc_a.max(acc_b));
    let gap = iv(norm3_upper(e)) * (iv(a.off) + iv(b.off) + iv(acc_a) + iv(acc_b));
    let steepest = |off: f64| {
        let left = (room - iv(off)).lo;
        if left <= 0.0 {
            None
        } else if gap.hi <= 0.0 {
            Some(f64::MAX)
        } else {
            Some((iv(left) / iv(round_up(gap.hi))).lo)
        }
    };
    let (Some(ka), Some(kb)) = (steepest(a.off), steepest(b.off)) else {
        return Ok(None);
    };
    let Some(ra) = a.region(e, ka, budget, stop)? else {
        return Ok(None);
    };
    Ok(b.region(e.map(|x| -x), kb, budget, stop)?
        .map(|rb| [ra, rb]))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    use super::super::cusp::PoleSide;
    use super::{Side, regions};

    /// `S(s, t) = (s (x0 + t (x1 - x0)), s y, z(s))` over the unit square, `s` along `u`,
    /// `z = 2 z1 s (1 - s) + z2 s^2`: a flat fan from the origin where `z2 = 2 z1`.
    fn fan([x0, x1]: [f64; 2], y: f64, [z1, z2]: [f64; 2]) -> Surface {
        let knots = |p: usize| {
            let ks = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            KnotVector::new(p, ks).unwrap()
        };
        let mut points = Vec::new();
        for (s, z) in [(0.0, 0.0), (0.5, z1), (1.0, z2)] {
            points.extend([x0, x1].map(|x| [s * x, s * y, z]));
        }
        let net = Net::new(3, 2, points).unwrap();
        let n = NurbsSurface::new(knots(2), knots(1), net, None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    fn asked(a: &Surface, b: &Surface, off: f64) -> Option<[Extent2d; 2]> {
        let side = |s| Side {
            s,
            pole: PoleSide::unit(),
            off,
        };
        let (a, b) = (side(a), side(b));
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        regions([&a, &b], [0.0; 2], 1e-5, budget, stop).unwrap()
    }

    /// Two flat fans on opposite sides of the vertex: the whole of both is taken, whichever way
    /// their walls stand, a pair in one plane included.
    #[test]
    fn fans_on_opposite_sides_are_taken_whole() {
        let a = fan([-1.0, 1.0], 1.0, [0.5, 1.0]);
        for y in [-1.0, 0.0, 1.0] {
            let b = fan([1.0, -1.0], y, [-0.5, -1.0]);
            let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            assert_eq!(asked(&a, &b, 0.0), Some([whole; 2]), "{y}");
        }
    }

    /// Two fans that share rays from the vertex are left to the asks. Two that share none are taken
    /// though they rise the same way: a plane through the vertex goes between them.
    #[test]
    fn fans_that_share_a_ray_are_not_taken() {
        let a = fan([-1.0, 1.0], 1.0, [0.5, 1.0]);
        for across in [[0.0, 0.0], [0.5, 2.0], [1.0, 2.0], [2.0, -2.0]] {
            let b = fan(across, 1.0, [0.5, 1.0]);
            assert_eq!(asked(&a, &b, 0.0), None, "{across:?}");
        }
        let beside = fan([2.0, 3.0], 1.0, [0.5, 1.0]);
        assert!(asked(&a, &beside, 0.0).is_some());
    }

    /// Two walls of one thin cone either side of its axis are parted by as little as its width,
    /// and are taken; nearly flat ones, whose points may be together far from a vertex they miss by
    /// a little, are not.
    #[test]
    fn walls_of_a_thin_cone_are_parted_by_its_width() {
        let wall = |y: f64| fan([-0.005, 0.005], y, [0.5, 1.0]);
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let of = |y: f64| asked(&wall(y), &wall(-y), 1.0e-9);
        assert_eq!(of(0.003), Some([whole; 2]));
        assert_eq!(of(1.0e-5), None);
    }

    /// A face that turns back at `s = 1/4` and comes down past the vertex is taken only short
    /// of its turn: what may cross is still asked.
    #[test]
    fn a_face_that_comes_back_is_taken_only_before_it_turns() {
        // z = s - 2 s^2: 0 again at s = 1/2, and -1 at 1.
        let a = fan([-1.0, 1.0], 0.0, [0.5, -1.0]);
        let b = fan([-1.0, 1.0], 0.0, [-0.5, -1.0]);
        let [ra, rb] = asked(&a, &b, 0.0).unwrap();
        assert!(ra.x_max() > 0.0 && ra.x_max() < 0.25, "{ra:?}");
        assert_eq!(rb.x_max(), 1.0);
    }

    /// Sides so far from the vertex that a common point could lie past the allowance prove
    /// nothing.
    #[test]
    fn sides_off_the_vertex_by_the_allowance_are_not_taken() {
        let a = fan([-1.0, 1.0], 1.0, [0.5, 1.0]);
        let b = fan([-1.0, 1.0], -1.0, [-0.5, -1.0]);
        assert!(asked(&a, &b, 1e-7).is_some());
        assert_eq!(asked(&a, &b, 1e-5), None);
    }
}
