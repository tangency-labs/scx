// Written for solidcorex. Apache-2.0.
//! A side of the domain along which the partial across it vanishes identically (row
//! `PF3223`): a wall raised on a cubic whose handle is collapsed on its end point (a font
//! glyph's), `S_u = 0` along the whole line `u = u0`. The normal `S_u x S_v` is zero there,
//! but the face has a limit normal across the line, and it is exact.
//!
//! **The stall** is read from the definition, never from a threshold: a NURBS net whose
//! last two control columns at that side are the same points with the same weights, at a
//! clamped end (then `S_u(u0, v) = 0` for every `v`, a rational net's too: the homogeneous
//! derivative is `p / dk (w_n P_n - w_{n-1} P_{n-1})` per row and `w_u` its weights' part, so
//! `S_u = (A_u - w_u S) / w` is zero where both match); an extrusion whose NURBS generator
//! stops so at an end of its range. A cubic with its end handle collapsed is such a net.
//!
//! **The limit normal.** With `S_u(u0, v) = 0` for all `v`, Taylor's theorem in `u` gives
//! `S_u(u0 + h, v) = h M` with `M` in the hull of `S_uu` over `[u0, u0 + h] x {v}`, so
//! `N(u0 + h, v) = h (M x S_v(u0 + h, v))`: the normal is a positive multiple of
//! `sigma (S_uu x S_v)` read near the line, `sigma` the sign of `h` on the face's side
//! (`+1` past a lower side, `-1` before an upper one). On the line it is the limit, exactly
//! `sigma (S_uu x S_v)(u0, v)` where that is not zero. Over a uv box reaching the line the
//! enclosure of `sigma (S_uu x S_v)` over the box holds a positive multiple of the normal at
//! every point of it ([`Surface::stalled_normal_over`]).

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::{Definition, Generator, Surface};

/// A side of the domain along which the partial across it vanishes identically (module
/// doc).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Stall {
    /// The parameter across the side: `U` for a side `u = at`.
    pub across: ParamAxis,
    /// The side's parameter.
    pub at: f64,
    /// Whether the domain lies above `at` (a lower side): `sigma = +1`.
    pub above: bool,
}

impl Stall {
    /// `sigma`: the sign of the step from the side into the domain.
    #[must_use]
    pub const fn sigma(self) -> f64 {
        if self.above { 1.0 } else { -1.0 }
    }

    /// Whether `x` (that parameter) is on the side, bit for bit.
    #[must_use]
    pub fn holds(self, uv: Point2) -> bool {
        let x = match self.across {
            ParamAxis::U => uv.x,
            ParamAxis::V => uv.y,
        };
        x == self.at
    }

    /// The approach into the domain across the side, the other direction from above.
    fn sides(self) -> [Approach; 2] {
        let inward = if self.above {
            Approach::Above
        } else {
            Approach::Below
        };
        match self.across {
            ParamAxis::U => [inward, Approach::Above],
            ParamAxis::V => [Approach::Above, inward],
        }
    }
}

impl Surface {
    /// The sides of the domain along which the partial across vanishes identically (module
    /// doc): a NURBS net's and an extrusion's NURBS generator's, read on their control
    /// points exactly; none for any other kind.
    #[must_use]
    pub fn stalls(&self) -> Vec<Stall> {
        match self {
            Self::Nurbs(n) => net_stalls(n),
            Self::Procedural(p) => match p.definition() {
                Definition::Extrusion(e) => {
                    let Generator::Nurbs(g) = e.generator() else {
                        return Vec::new();
                    };
                    let range = e.range();
                    let d = g.domain();
                    let pts = g.points();
                    let same_w = |i: usize, j: usize| {
                        g.weights()
                            .is_none_or(|w| w.get(i).is_some_and(|a| w.get(j) == Some(a)))
                    };
                    let n = pts.len();
                    let p = g.degree();
                    let knots = g.knots();
                    let mut out = Vec::new();
                    if n > 2
                        && p >= 2
                        && range.min() == d.min()
                        && knots.iter().take(p + 1).all(|&k| k == d.min())
                        && pts.first() == pts.get(1)
                        && same_w(0, 1)
                    {
                        out.push(Stall {
                            across: ParamAxis::U,
                            at: d.min(),
                            above: true,
                        });
                    }
                    if n > 2
                        && p >= 2
                        && range.max() == d.max()
                        && knots.iter().rev().take(p + 1).all(|&k| k == d.max())
                        && pts.get(n - 1) == pts.get(n - 2)
                        && same_w(n - 1, n - 2)
                    {
                        out.push(Stall {
                            across: ParamAxis::U,
                            at: d.max(),
                            above: false,
                        });
                    }
                    out
                }
                _ => Vec::new(),
            },
            _ => Vec::new(),
        }
    }

    /// The stall whose side holds `uv` exactly ([`Surface::stalls`]), if any.
    #[must_use]
    pub fn stall_at(&self, uv: Point2) -> Option<Stall> {
        self.stalls().into_iter().find(|s| s.holds(uv))
    }

    /// The limit normal at `uv` on a stalled side, from the domain's side: the unit
    /// `sigma (S_uu x S_v)` (or `sigma (S_u x S_vv)` across `v`), exact (module doc).
    /// `None` off every stalled side and where that product is too short to point.
    #[must_use]
    pub fn stalled_normal(&self, uv: Point2) -> Option<UnitVec3> {
        let s = self.stall_at(uv)?;
        let j = self.jet::<2>(uv, s.sides());
        let n = match s.across {
            ParamAxis::U => j.get(2, 0)?.cross(j.get(0, 1)?),
            ParamAxis::V => j.get(1, 0)?.cross(j.get(0, 2)?),
        };
        (n * s.sigma()).normalized()
    }

    /// A box holding a positive multiple of the normal at every point of `uv`, a box
    /// reaching a stalled side ([`Surface::stalls`]) from the domain: `sigma (S_uu x S_v)`
    /// enclosed over it ([`Surface::swept_jet_over`]; module doc). `None` where `uv` does not
    /// reach a stalled side or the box cannot be enclosed.
    #[must_use]
    pub fn stalled_normal_over(&self, uv: Extent2d) -> Option<Vec3<Ivl>> {
        let s = self.stalls().into_iter().find(|s| {
            let (lo, hi) = match s.across {
                ParamAxis::U => (uv.min().x, uv.max().x),
                ParamAxis::V => (uv.min().y, uv.max().y),
            };
            if s.above { lo == s.at } else { hi == s.at }
        })?;
        let far = match (s.across, s.above) {
            (ParamAxis::U, true) => uv.max().x,
            (ParamAxis::U, false) => uv.min().x,
            (ParamAxis::V, true) => uv.max().y,
            (ParamAxis::V, false) => uv.min().y,
        };
        if !self.stall_reaches(s, far) {
            return None;
        }
        let j = self.swept_jet_over(uv)?;
        let n = match s.across {
            ParamAxis::U => j.suu.cross(j.sv),
            ParamAxis::V => j.su.cross(j.svv),
        };
        Some(n * Ivl::from(s.sigma()))
    }
}

impl Surface {
    /// Whether Taylor's form at the stalled side `stall` holds out to `far` across it (module
    /// doc, "The limit normal"): no knot of the across axis strictly between `stall.at` and
    /// `far` has multiplicity at least the degree, so `S_u` is continuous there and
    /// `S_u(u0 + h, v) = h M` with `M` in the hull of `S_uu` (row `PF3223`, stall-review-1 F1).
    /// Past a knot of multiplicity `p` (a C0 parameterisation, legal G1 geometry: a font
    /// spline imported as one NURBS) `S_u` jumps, and the true point carries a first-order
    /// term no hull of `S_uu` holds; a C1 knot (multiplicity `p - 1`) is fine, the integral
    /// form still holds with the hull. Read on the net's knots across, or an extrusion's NURBS
    /// generator's; `false` for every other kind (none stalls).
    #[must_use]
    pub fn stall_reaches(&self, stall: Stall, far: f64) -> bool {
        let (lo, hi) = (stall.at.min(far), stall.at.max(far));
        let smooth = |kv: &scx_nurbs::KnotVector| {
            let p = kv.degree();
            kv.breakpoints()
                .all(|(k, times)| !(lo < k && k < hi && times >= p))
        };
        match (self, stall.across) {
            (Self::Nurbs(n), axis) => smooth(n.knot_vector(axis)),
            (Self::Procedural(p), ParamAxis::U) => match p.definition() {
                Definition::Extrusion(e) => match e.generator() {
                    Generator::Nurbs(g) => smooth(g.knot_vector()),
                    _ => false,
                },
                _ => false,
            },
            _ => false,
        }
    }
}

/// A NURBS net's stalled sides (module doc).
fn net_stalls(n: &NurbsSurface<3>) -> Vec<Stall> {
    let mut out = Vec::new();
    let pts = n.points();
    let w = n.weights();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    let same = |a: (usize, usize), b: (usize, usize)| {
        pts.get(a.0, a.1).is_some()
            && pts.get(a.0, a.1) == pts.get(b.0, b.1)
            && w.is_none_or(|w| w.get(a.0, a.1) == w.get(b.0, b.1))
    };
    for (axis, count) in [(ParamAxis::U, rows), (ParamAxis::V, cols)] {
        let p = n.degree(axis);
        let knots = n.knots(axis);
        let (Some(&lo), Some(&hi)) = (knots.first(), knots.last()) else {
            continue;
        };
        if count < 3 || p < 2 || n.period(axis).is_some() {
            continue;
        }
        let across = |k: usize| -> Vec<(usize, usize)> {
            match axis {
                ParamAxis::U => (0..cols).map(|j| (k, j)).collect(),
                ParamAxis::V => (0..rows).map(|i| (i, k)).collect(),
            }
        };
        let side = |a: usize, b: usize| {
            across(a)
                .into_iter()
                .zip(across(b))
                .all(|(x, y)| same(x, y))
        };
        if knots.iter().take(p + 1).all(|&k| k == lo) && side(0, 1) {
            out.push(Stall {
                across: axis,
                at: lo,
                above: true,
            });
        }
        if knots.iter().rev().take(p + 1).all(|&k| k == hi) && side(count - 1, count - 2) {
            out.push(Stall {
                across: axis,
                at: hi,
                above: false,
            });
        }
    }
    out
}

impl Surface {
    /// About how far, in radians, the normal turns within `reach` of the stalled side at
    /// `uv` (a radial spread, as `2 k reach` is for a regular face, doubled the same way):
    /// across the side the face lies along `S_uu h^2 / 2`, so it reaches `reach` at
    /// `h = sqrt(2 reach / |S_uu|)` and its tangent has turned by about
    /// `|S_uuu| h / |S_uu|` there; along the side it bends by `|S_vv| / |S_v|^2`. `None` off
    /// every stalled side and where `S_uu` (or `S_v`) is zero.
    #[must_use]
    pub fn stalled_turn(&self, uv: Point2, reach: f64) -> Option<f64> {
        let s = self.stall_at(uv)?;
        let j = self.jet::<3>(uv, s.sides());
        let (second, third, along, bend) = match s.across {
            ParamAxis::U => (j.get(2, 0)?, j.get(3, 0)?, j.get(0, 1)?, j.get(0, 2)?),
            ParamAxis::V => (j.get(0, 2)?, j.get(0, 3)?, j.get(1, 0)?, j.get(2, 0)?),
        };
        let (a, l) = (second.length(), along.length());
        let h = (2.0 * reach / a).sqrt();
        let turn = 2.0 * (third.length() * h / a + bend.length() / (l * l) * reach);
        turn.is_finite().then_some(turn)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::{Extrusion, Procedural};

    /// A glyph's cubic `a, c1, tip, tip`: its end handle collapsed on its end point.
    fn collapsed() -> [[f64; 3]; 4] {
        [
            [0.0, 0.0, 0.0],
            [6.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [10.0, 10.0, 0.0],
        ]
    }

    /// The cubic `pts` raised by 3 along z as a ruled net (rows along u, two columns).
    fn wall(pts: [[f64; 3]; 4]) -> Surface {
        let mut net = Vec::new();
        for p in pts {
            net.extend([p, [p[0], p[1], 3.0]]);
        }
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(u, v, Net::new(4, 2, net).unwrap(), None).unwrap(),
        ))
    }

    fn extruded(pts: [[f64; 3]; 4]) -> Surface {
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let g = Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, pts.to_vec(), None).unwrap(),
        ));
        let ext = |a, b| Extent1d::new(a, b).unwrap();
        let e = Extrusion::new(&g, ext(0.0, 1.0), Vec3::new(0.0, 0.0, 3.0), ext(0.0, 1.0)).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(e).unwrap()))
    }

    /// The limit normal on the stalled side is the normal's limit from inside, and is the
    /// arrival tangent `tip - c1` turned by the extrusion: `(4, 10, 0) x z`, unit.
    #[test]
    fn a_collapsed_handles_wall_has_its_limit_normal_on_the_stalled_side() {
        let t = Vec3::new(4.0, 10.0, 0.0);
        let want = t
            .cross(Vec3::new(0.0, 0.0, 1.0))
            .normalized()
            .unwrap()
            .as_vec();
        for s in [wall(collapsed()), extruded(collapsed())] {
            assert_eq!(
                s.stalls(),
                vec![Stall {
                    across: ParamAxis::U,
                    at: 1.0,
                    above: false
                }]
            );
            let uv = Point2::new(1.0, 0.5);
            assert!(s.normal(uv, [Approach::Below; 2]).is_none());
            let n = s.stalled_normal(uv).unwrap().as_vec();
            assert!((n - want).length() < 1e-12, "{n:?}");
            let near = s
                .normal(Point2::new(1.0 - 1e-7, 0.5), [Approach::Above; 2])
                .unwrap()
                .as_vec();
            assert!((n - near).length() < 1e-5, "{n:?} {near:?}");
            // Over a box reaching the side, a positive multiple of every normal in it.
            let bx = Extent2d::from_bounds(1.0 - 1e-3, 0.0, 1.0, 1.0).unwrap();
            let over = s.stalled_normal_over(bx).unwrap();
            for x in [1.0 - 1e-3, 1.0 - 1e-5] {
                let m = s
                    .normal(Point2::new(x, 0.3), [Approach::Above; 2])
                    .unwrap()
                    .as_vec();
                for (c, w) in [(over.x, m.x), (over.y, m.y), (over.z, m.z)] {
                    assert!(
                        (c.lo <= 0.0 || w >= 0.0) && (c.hi >= 0.0 || w <= 0.0),
                        "{over:?} {m:?}"
                    );
                }
            }
            // A box off the side is not read so.
            let off = Extent2d::from_bounds(0.5, 0.0, 0.9, 1.0).unwrap();
            assert!(s.stalled_normal_over(off).is_none());
            assert!(
                s.stalled_turn(uv, 1e-6)
                    .is_some_and(|w| w > 0.0 && w < 1e-2)
            );
        }
    }

    /// A ruled net and an extrusion on the cubic spline `pts` over `knots` (rows along u).
    fn on_spline(pts: &[[f64; 3]], knots: &[f64]) -> [Surface; 2] {
        let mut net = Vec::new();
        for p in pts {
            net.extend([*p, [p[0], p[1], 3.0]]);
        }
        let kv = || KnotVector::new(3, knots.to_vec()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let wall = Surface::Nurbs(Arc::new(
            NurbsSurface::new(kv(), v, Net::new(pts.len(), 2, net).unwrap(), None).unwrap(),
        ));
        let g = Curve::Nurbs(Arc::new(NurbsCurve::new(kv(), pts.to_vec(), None).unwrap()));
        let ext = |a, b| Extent1d::new(a, b).unwrap();
        let e = Extrusion::new(&g, ext(0.0, 1.0), Vec3::new(0.0, 0.0, 3.0), ext(0.0, 1.0)).unwrap();
        [
            wall,
            Surface::Procedural(Arc::new(Procedural::new(e).unwrap())),
        ]
    }

    /// stall-review-1 F1: a wall stalled at `u = 0` whose spline has a knot of multiplicity
    /// the degree at `u = 0.01` (G1 there, C0 in its parameter: slow, then fast). Taylor's
    /// second-order form holds only up to that knot, so a band or box past it is not read as
    /// stalled; a C1 knot (multiplicity `p - 1`) does not stop it.
    #[test]
    fn a_stall_is_read_only_up_to_a_c0_knot_across() {
        let (d, q) = (0.01, 1e-5);
        let pts = [
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [q, 0.0, 0.0],
            [2.0 * q, 0.0, 0.0],
            [0.03, 0.0, 0.0],
            [0.06, 0.02, 0.0],
            [0.06, 0.1, 0.0],
        ];
        let c0 = [0.0, 0.0, 0.0, 0.0, d, d, d, 1.0, 1.0, 1.0, 1.0];
        let low = Stall {
            across: ParamAxis::U,
            at: 0.0,
            above: true,
        };
        let band = |w: f64| Extent2d::from_bounds(0.0, 0.0, w, 1.0).unwrap();
        for s in on_spline(&pts, &c0) {
            assert_eq!(s.stalls(), vec![low]);
            assert!(s.stall_reaches(low, 0.005));
            // The knot itself is not strictly inside: up to it the form holds.
            assert!(s.stall_reaches(low, d));
            assert!(!s.stall_reaches(low, 0.2));
            assert!(s.stalled_normal_over(band(0.005)).is_some());
            assert!(s.stalled_normal_over(band(0.2)).is_none());
        }
        // The same start with a C1 knot at `d` (one point fewer): read across it.
        let c1 = [0.0, 0.0, 0.0, 0.0, d, d, 1.0, 1.0, 1.0, 1.0];
        let mut fewer = pts.to_vec();
        fewer.remove(3);
        for s in on_spline(&fewer, &c1) {
            assert_eq!(s.stalls(), vec![low]);
            assert!(s.stall_reaches(low, 0.2));
            assert!(s.stalled_normal_over(band(0.2)).is_some());
        }
    }

    /// A handle not collapsed, or collapsed only to within a rounding, is no stall: read
    /// exactly, never by a threshold.
    #[test]
    fn a_handle_off_its_end_point_is_no_stall() {
        let mut p = collapsed();
        p[2] = [9.0, 10.0, 0.0];
        assert!(wall(p).stalls().is_empty());
        assert!(extruded(p).stalls().is_empty());
        p[2] = [10.0, 10.0f64.next_up(), 0.0];
        assert!(wall(p).stalls().is_empty());
        assert!(wall(p).stalled_normal(Point2::new(1.0, 0.5)).is_none());
    }
}
