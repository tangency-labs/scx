// Written for solidcorex. Apache-2.0.
//! A plane against a NURBS face whose net lies on one side of it, up to rows next to a side
//! of its domain (row `PF1502`, rig 2903's rim round: the corner patches against the floor
//! they leave tangentially, whose stored tangent row sits a unit of rounding below it).
//!
//! **Heights.** With positive weights a NURBS surface's height over a plane is
//! `h(u, v) = sum N_i(u) M_j(v) H_ij / sum N_i M_j w_ij`, `H_ij = w_ij h_ij` the height of
//! the homogeneous control point (each found exactly, in expansions, on the surface's own
//! stored points, then bounded by doubles checked against the exact value). Take the rows
//! of controls across one parameter `t` (`k` the row's index from the domain's low end,
//! `p >= 1` the degree, clamped knots `T`, no interior knot past multiplicity `p`), and a
//! sign `s`. Where every control of every row `k >= p` has `s H > 0`, at least `H_min`,
//! and the rows `k < p` have `s H >= -H_neg` (`H_neg >= 0`), a common point (`h = 0`) has
//! `0 >= H_min F(t) - H_neg (1 - F(t))`, `F(t) = sum_{k >= p} N_k(t)` (the other
//! parameter's functions sum to one), so `F(t) <= R = H_neg / (H_min + H_neg)`.
//!
//! **Reach.** `F` does not decrease (`F' = p N_{p, p-1} / (T_{2p} - T_p) >= 0`), and on the
//! first span `[a, b] = [T_p, T_{p+1}]` it is `N_p(t) = (t - a)^p / prod_{j=1..p}(T_{p+j} - a)`
//! (Cox-de Boor: on its first span a basis function is that product). So for any
//! `a < t_1 <= b` with `N_p(t_1) > R`, a common point has `t < t_1`: it lies within `t_1 - a`
//! in parameter of the domain's low side (likewise the high side, on the mirrored knots).
//! `t_1` is `a` plus twice `(R prod)^(1/p)`, and `N_p(t_1) > R` is checked in outward
//! interval arithmetic; `R = 0` (no row below the plane, the exact case) gives the side.
//!
//! **Within the allowance.** A point of the face at parameter `t < t_1` reaches the face's
//! boundary along the iso-line to the domain's side within `t_1 - a` in parameter (the
//! face lies in the domain, so the side's point, if in the face, is on its boundary), so
//! within `(t_1 - a) |S_t|` in space, `|S_t|` certified over the strip `[a, t_1]`
//! ([`super::band::speeds`]); its boundary edges lie within the face's accuracy of that,
//! or within their measured gap where the recorded accuracy leaves no room
//! ([`boundary_within`]: 2903's patches record the allowance itself).
//! Where that is within the pair's allowance no common point scores past it, and the pair
//! holds no crossing. No tolerance is chosen: the reach comes from the net's own heights
//! (on 2903 the tangent row's `H_neg` is one unit of rounding, so the reach is ~1e-8 of
//! the allowance), and it is decided before anything is asked.

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

/// Whether the plane of one of `a`, `b` meets the other, a NURBS surface, only within the
/// allowance of that face's boundary, from the net (module doc); false for any other pair
/// of kinds. `fits(k, strip, room)` says whether face `k`'s boundary edges lie within
/// `room` of its boundary's images in uv over `strip`; `allowed` is the pair's allowance.
pub(super) fn meets_near_sides_only(
    a: &Surface,
    b: &Surface,
    allowed: f64,
    mut fits: impl FnMut(usize, Extent2d, f64) -> bool,
) -> bool {
    let (plane, s, n, k) = match (a, b) {
        (Surface::Plane(p), Surface::Nurbs(n)) => (p, b, n, 1),
        (Surface::Nurbs(n), Surface::Plane(p)) => (p, a, n, 0),
        _ => return false,
    };
    let Some(heights) = heights(plane, n) else {
        return false;
    };
    [1.0, -1.0].into_iter().any(|way| {
        [ParamAxis::U, ParamAxis::V].into_iter().any(|axis| {
            [false, true].into_iter().any(|high| {
                let side = Side { way, axis, high };
                let Some((reach, strip)) = within(s, n, &heights, side) else {
                    return false;
                };
                // What the reach leaves of the allowance, rounded down.
                let room = Ivl::from(allowed).sub_ulp(Ivl::from(reach)).lo;
                room >= 0.0 && fits(k, strip, room)
            })
        })
    })
}

/// Whether `face`'s boundary edges lie within `room` (mm) of the images of its boundary in
/// uv over `strip`: over each use whose pcurve's enclosure meets the strip, the face's
/// accuracy `acc` (or the use's recorded bound, if larger) where that is within `room`;
/// else, past the `zone`, the pcurve's image measured against the edge
/// ([`super::band::image_gap`], row `PF1483`'s measured edges, capped at `room` so that it
/// stops once it cannot fit). A collapsed edge's use meeting the strip takes its accuracy
/// as recorded. False where an enclosure is not finite.
pub(super) fn boundary_within(
    face: Face<'_>,
    strip: Extent2d,
    acc: f64,
    zone: f64,
    room: f64,
    budget: &mut Budget,
) -> bool {
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let acc = u
            .bound()
            .map_or(acc, |r| acc.max(r.acc.reveal_length().mm()));
        let (pcurve, on) = match u.geom() {
            UseGeom::Point(at) => {
                if strip.contains_point(*at, 0.0) && acc > room {
                    return false;
                }
                continue;
            }
            UseGeom::Pcurve {
                curve: pcurve,
                interval: on,
            } => (pcurve, on),
        };
        let p = pcurve.enclose_over(on.min(), on.max());
        if ![p.x.lo, p.x.hi, p.y.lo, p.y.hi]
            .iter()
            .all(|x| x.is_finite())
        {
            return false;
        }
        let meets = p.x.lo <= strip.x_max()
            && p.x.hi >= strip.x_min()
            && p.y.lo <= strip.y_max()
            && p.y.hi >= strip.y_min();
        if !meets || acc <= room {
            continue;
        }
        let edge = u.edge();
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        if acc <= zone || *interval != *on {
            return false;
        }
        // Only the stretch of the pcurve inside the strip can hold the point a common point
        // reaches, so only that stretch is measured.
        let Some((t0, t1)) = stretch_in(pcurve, (on.min(), on.max()), strip) else {
            continue;
        };
        // perf: one measured gap per edge use beside a side whose reach is proved and whose
        // recorded accuracy leaves no room, over its stretch in the strip, as the bands
        // measure theirs (row PF1483).
        let measured =
            super::band::image_gap(face.surface(), pcurve, curve, (t0, t1), zone, room, budget);
        if !measured.is_some_and(|g| g <= room) {
            return false;
        }
    }
    true
}

/// How many equal pieces [`stretch_in`] reads a pcurve in: a choice of method, as the bands'
/// first pieces are (each piece one enclosure in uv).
const PIECES: usize = 64;

/// The hull of the pieces of `pcurve` over `[t0, t1]` (cut in [`PIECES`]) whose enclosures
/// meet `strip`: every parameter where the pcurve lies in the strip is inside it. `None`
/// where no piece meets it.
fn stretch_in(pcurve: &Curve2, (t0, t1): (f64, f64), strip: Extent2d) -> Option<(f64, f64)> {
    let at = |k: usize| {
        if k >= PIECES {
            t1
        } else {
            t0 + (t1 - t0) * (k as f64 / PIECES as f64)
        }
    };
    let mut out: Option<(f64, f64)> = None;
    for k in 0..PIECES {
        let (a, b) = (at(k), at(k + 1));
        let p = pcurve.enclose_over(a, b);
        let meets = p.x.lo <= strip.x_max()
            && p.x.hi >= strip.x_min()
            && p.y.lo <= strip.y_max()
            && p.y.hi >= strip.y_min();
        if meets {
            out = Some(out.map_or((a, b), |(lo, _)| (lo, b)));
        }
    }
    out
}

/// One side of a net: the sign `way` its rows from the side are read with, the parameter
/// `axis` they lie across, and whether it is the domain's `high` end.
#[derive(Clone, Copy)]
struct Side {
    way: f64,
    axis: ParamAxis,
    high: bool,
}

/// How far in space a common point of the plane and `n` may lie from `side` of its domain
/// (module doc), an upper bound, and the strip of parameters every such point lies in;
/// `None` where the rows do not give one.
fn within(
    s: &Surface,
    n: &NurbsSurface<3>,
    heights: &[Ivl],
    side: Side,
) -> Option<(f64, Extent2d)> {
    let Side { way, axis, high } = side;
    let kv = n.knot_vector(axis);
    let p = kv.degree();
    let cols = n.points().ncols();
    let (count, across) = match axis {
        ParamAxis::U => (n.points().nrows(), cols),
        ParamAxis::V => (cols, n.points().nrows()),
    };
    if p == 0 || !kv.is_clamped() || kv.check_continuous().is_err() || count <= p {
        return None;
    }
    // The height bounds of control `j` of row `k`, `k` counted from the side, times `way`.
    let height = |k: usize, j: usize| {
        let k = if high { count - 1 - k } else { k };
        let (i, j) = match axis {
            ParamAxis::U => (k, j),
            ParamAxis::V => (j, k),
        };
        let x = heights.get(i * cols + j).copied()?;
        Some(if way > 0.0 { x } else { Ivl::new(-x.hi, -x.lo) })
    };
    let mut h_min = f64::INFINITY;
    for k in p..count {
        for j in 0..across {
            let lo = height(k, j)?.lo;
            if lo.is_nan() || lo <= 0.0 {
                return None;
            }
            h_min = h_min.min(lo);
        }
    }
    let mut h_neg = 0.0f64;
    for k in 0..p {
        for j in 0..across {
            h_neg = h_neg.max(-height(k, j)?.lo);
        }
    }
    // The knots read from the side: mirrored for the high end (exact).
    let mirrored;
    let knots: &KnotVector = if high {
        mirrored = kv.negated();
        &mirrored
    } else {
        kv
    };
    let (a, t1, width) = reach(knots.knots(), p, h_min, h_neg)?;
    // The strip `[a, t1]` from the side, in the surface's own parameters.
    let along = if high {
        Extent1d::new(-t1, -a)?
    } else {
        Extent1d::new(a, t1)?
    };
    let d = n.domain();
    let strip = match axis {
        ParamAxis::U => Extent2d::from_intervals(along, d.y_interval()),
        ParamAxis::V => Extent2d::from_intervals(d.x_interval(), along),
    };
    if width == 0.0 {
        return Some((0.0, strip));
    }
    let speeds = super::band::speeds(s, strip)?;
    let speed = match axis {
        ParamAxis::U => speeds[0],
        ParamAxis::V => speeds[1],
    };
    let out = Ivl::from(width).mul_ulp(Ivl::from(speed)).hi;
    out.is_finite().then_some((out, strip))
}

/// For knots `t` read from the low side, degree `p`, the far rows' least height `h_min > 0`
/// and the near rows' deepest `h_neg >= 0`: the side `a`, a parameter `t1` no common point
/// reaches, and an upper bound on `t1 - a` (module doc, "Reach"); `t1 = a` and width zero
/// where no row lies below the plane. `None` where `t1` would leave the first span.
fn reach(t: &[f64], p: usize, h_min: f64, h_neg: f64) -> Option<(f64, f64, f64)> {
    let (a, b) = (*t.get(p)?, *t.get(p + 1)?);
    if b.partial_cmp(&a) != Some(core::cmp::Ordering::Greater)
        || !h_min.is_finite()
        || !h_neg.is_finite()
    {
        return None;
    }
    if h_neg == 0.0 {
        return Some((a, a, 0.0));
    }
    let r = Ivl::from(h_neg)
        .div_ulp(Ivl::from(h_min).add_ulp(Ivl::from(h_neg)))
        .hi;
    // `prod_{j=1..p} (t_{p+j} - a)`, outward.
    let mut prod = Ivl::from(1.0);
    for j in 1..=p {
        prod = prod.mul_ulp(Ivl::from(*t.get(p + j)?).sub_ulp(Ivl::from(a)));
    }
    let root = fmath::powf(r * prod.hi, 1.0 / p as f64);
    let t1 = a + 2.0 * root;
    if !(t1 > a && t1 <= b) {
        return None;
    }
    // `N_p(t1) > r`, outward: then every common point lies short of `t1`.
    let x = Ivl::from(t1).sub_ulp(Ivl::from(a));
    let mut g = Ivl::from(1.0);
    for _ in 0..p {
        g = g.mul_ulp(x);
    }
    (g.div_ulp(prod).lo > r).then_some((a, t1, x.hi))
}

/// Each control's homogeneous height over the plane, `(w P - w O) . z` (`(P - O) . z` where
/// the net is not rational), as doubles bounding the exact value, in the net's row-major
/// order; `None` where a coordinate is not finite, a weight not positive, or a bound does
/// not check.
fn heights(plane: &Plane, n: &NurbsSurface<3>) -> Option<Vec<Ivl>> {
    let f = plane.frame();
    let (o, z) = (f.origin(), f.z().as_vec());
    let (o, z) = ([o.x, o.y, o.z], [z.x, z.y, z.z]);
    let finite = |q: &[f64]| q.iter().all(|x| x.is_finite());
    let height = |q: &[f64], w: f64| {
        if !finite(q) || !w.is_finite() || w <= 0.0 {
            return None;
        }
        let mut h = Expansion::default();
        for ((&qk, &ok), &zk) in q.iter().zip(&o).zip(&z) {
            let d = if w == 1.0 {
                Expansion::difference(qk, ok)
            } else {
                Expansion::of(qk).sub(&Expansion::of(w).mul(&Expansion::of(ok)))
            };
            h = h.add(&d.mul(&Expansion::of(zk)));
        }
        bound(&h)
    };
    let out: Option<Vec<Ivl>> = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => wp
            .rows()
            .flatten()
            .zip(w.rows().flatten())
            .map(|(q, &w)| height(q, w))
            .collect(),
        _ => n
            .points()
            .rows()
            .flatten()
            .map(|q| height(q, 1.0))
            .collect(),
    };
    let out = out?;
    (out.len() == n.points().nrows() * n.points().ncols()).then_some(out)
}

/// Doubles below and above the exact `h`: its nearest double moved two units each way,
/// each end checked against `h` exactly; zero exactly where `h` is.
fn bound(h: &Expansion) -> Option<Ivl> {
    if h.sign() == 0 {
        return Some(Ivl::from(0.0));
    }
    let x = h.quotient(&Expansion::of(1.0));
    if !x.is_finite() {
        return None;
    }
    let (lo, hi) = (x.next_down().next_down(), x.next_up().next_up());
    let held = h.sub(&Expansion::of(lo)).sign() >= 0 && Expansion::of(hi).sub(h).sign() >= 0;
    held.then_some(Ivl::new(lo, hi))
}

#[cfg(test)]
mod tests {
    //! Closed forms: a rational biquadratic round leaving the floor `z = 3` tangentially
    //! (rig 2903's corner patch) meets it only on its low `v` side, and still within the
    //! allowance of it when its tangent row is stored a unit of rounding below the floor
    //! (as 2903's is); the same patch pressed through the floor by 0.1 does not; a trough
    //! touching the floor along its middle (`z = 3 + (2u - 1)^2`, whose middle controls lie
    //! below it) is not decided. A plain patch whose two side rows sit `e` below the floor
    //! meets it at `v = sqrt(e)` (its height is `v^2 - e`), inside the reach found.
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use super::*;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs_surface::Net;

    fn floor() -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 3.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    }

    /// 2903's corner round F0 (rows along u, columns along v), lowered by `dz`.
    fn corner(dz: f64) -> Surface {
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let pts = vec![
            [54.0, 36.0, 3.0],
            [54.0, 37.0, 3.0],
            [54.0, 37.0, 4.0],
            [56.0, 36.0, 3.0],
            [57.0, 37.0, 3.0],
            [57.0, 37.0, 4.0],
            [56.0, 34.0, 3.0],
            [57.0, 34.0, 3.0],
            [57.0, 34.0, 4.0],
        ]
        .into_iter()
        .map(|[x, y, z]| [x, y, z - dz])
        .collect();
        let w = vec![1.0, r, 1.0, r, 0.5, r, 1.0, r, 1.0];
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                k(),
                k(),
                Net::new(3, 3, pts).unwrap(),
                Some(Net::new(3, 3, w).unwrap()),
            )
            .unwrap(),
        ))
    }

    /// 2903's allowance.
    const ALLOWED: f64 = 3.2e-4;

    fn meets(a: &Surface, b: &Surface) -> bool {
        meets_near_sides_only(a, b, ALLOWED, |_, _, _| true)
    }

    #[test]
    fn a_round_leaving_a_floor_tangentially_meets_it_only_on_its_side() {
        assert!(meets(&floor(), &corner(0.0)));
        assert!(meets(&corner(0.0), &floor()));
        assert!(!meets(&floor(), &corner(0.1)));
        // Exactly on the side: decided with no allowance at all.
        assert!(meets_near_sides_only(
            &floor(),
            &corner(0.0),
            0.0,
            |_, _, _| true
        ));
    }

    #[test]
    fn a_tangent_row_a_unit_below_the_floor_meets_it_within_the_allowance() {
        let ulp = 3.0 - 3.0f64.next_down();
        assert!(meets(&floor(), &corner(ulp)));
        assert!(meets(&corner(ulp), &floor()));
        // The reach is not zero: with no allowance it does not decide.
        assert!(!meets_near_sides_only(
            &floor(),
            &corner(ulp),
            0.0,
            |_, _, _| true
        ));
        // The face's accuracy takes the allowance.
        let acc = |k: usize, _, room: f64| (if k == 1 { ALLOWED } else { 0.0 }) <= room;
        assert!(!meets_near_sides_only(&floor(), &corner(ulp), ALLOWED, acc));
        // The NURBS face is asked about its own boundary only.
        let other = |k: usize, _, room: f64| (if k == 0 { ALLOWED } else { 0.0 }) <= room;
        assert!(meets_near_sides_only(
            &floor(),
            &corner(ulp),
            ALLOWED,
            other
        ));
    }

    #[test]
    fn a_patch_dipping_below_the_floor_meets_it_inside_the_reach() {
        let e = 1e-10;
        let mut pts = Vec::new();
        for x in [0.0, 1.0, 2.0] {
            for (y, z) in [(0.0, 3.0 - e), (1.0, 3.0 - e), (2.0, 4.0 - e)] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
        let Surface::Plane(p) = floor() else {
            unreachable!()
        };
        let h = heights(&p, &n).unwrap();
        let side = Side {
            way: 1.0,
            axis: ParamAxis::V,
            high: false,
        };
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let (reach, strip) = within(&s, &n, &h, side).unwrap();
        assert!(strip.y_min() == 0.0 && strip.y_max() > 0.0 && strip.x_max() == 1.0);
        // The common points lie at `v = sqrt(e)`, the speed `|S_v|` there is about 2.
        let truth = 2.0 * e.sqrt();
        assert!(reach >= truth, "{reach} < {truth}");
        assert!(reach < 4.0 * truth, "{reach}");
        assert!(meets(&floor(), &s));
        // The bound on the first span itself: `N_2(t) = t^2` on `[0, 1]`.
        let (a, t1, width) = reach_of(e);
        assert_eq!(a, 0.0);
        assert!(t1 > e.sqrt() && t1 * t1 > e && width >= t1, "{t1} {width}");
    }

    fn reach_of(e: f64) -> (f64, f64, f64) {
        reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, e).unwrap()
    }

    #[test]
    fn rows_too_deep_leave_the_first_span_undecided() {
        assert!(reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, 1.0).is_none());
        assert_eq!(
            reach(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, 1.0, 0.0),
            Some((0.0, 0.0, 0.0))
        );
    }

    #[test]
    fn a_trough_touching_a_floor_inside_its_domain_is_not_decided() {
        let mut pts = Vec::new();
        for (x, z) in [(0.0, 4.0), (1.0, 2.0), (2.0, 4.0)] {
            for y in [0.0, 1.0, 2.0] {
                pts.push([x, y, z]);
            }
        }
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let trough = Surface::Nurbs(Arc::new(
            NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap(),
        ));
        assert!(!meets(&floor(), &trough));
    }
}
