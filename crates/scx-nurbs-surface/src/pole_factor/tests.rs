// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_nurbs::{Approach, KnotVector};

use super::{cross, dot};
use crate::{Net, NurbsSurface, ParamAxis};

/// A Bezier net from Cartesian points and weights, rows along `u`.
pub(crate) fn rational(du: usize, dv: usize, rows: &[&[([f64; 3], f64)]]) -> NurbsSurface<3> {
    let k = |d: usize| {
        let mut t = vec![0.0; d + 1];
        t.extend(vec![1.0; d + 1]);
        KnotVector::new(d, t).unwrap()
    };
    let (r, c) = (rows.len(), rows[0].len());
    let pts = rows
        .iter()
        .flat_map(|row| row.iter().map(|&(p, _)| p))
        .collect();
    let ws = rows
        .iter()
        .flat_map(|row| row.iter().map(|&(_, w)| w))
        .collect();
    NurbsSurface::new(
        k(du),
        k(dv),
        Net::new(r, c, pts).unwrap(),
        Some(Net::new(r, c, ws).unwrap()),
    )
    .unwrap()
}

/// The pin's smooth order-1 polar cap (`sheets.rs`,
/// `smooth_order1_pole_patch_is_certified_and_offset`): a rational biquadratic whose `v = 0`
/// side is the point (5, 5, 0), the tight corner of an r = 2, R = 5 box.
pub(crate) fn polar_cap() -> NurbsSurface<3> {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    rational(
        2,
        2,
        &[
            &[
                ([5.0, 5.0, 0.0], 1.0),
                ([0.0, 2.0, 0.0], c),
                ([0.0, 2.0, 5.0], 1.0),
            ],
            &[
                ([5.0, 5.0, 0.0], c),
                ([0.0, 0.0, 0.0], c * c),
                ([0.0, 0.0, 5.0], c),
            ],
            &[
                ([5.0, 5.0, 0.0], 1.0),
                ([2.0, 0.0, 0.0], c),
                ([2.0, 0.0, 5.0], 1.0),
            ],
        ],
    )
}

/// The pin's `sharp_cone_pole_is_not_falsely_certified`: a quarter cone, its `v = 0` side its
/// apex, whose leaving directions span a cone, not a plane.
pub(crate) fn cone() -> NurbsSurface<3> {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    rational(
        2,
        1,
        &[
            &[([0.0, 0.0, 0.0], 1.0), ([2.0, 0.0, 2.0], 1.0)],
            &[([0.0, 0.0, 0.0], c), ([2.0, 2.0, 2.0], c)],
            &[([0.0, 0.0, 0.0], 1.0), ([0.0, 2.0, 2.0], 1.0)],
        ],
    )
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn unit(a: [f64; 3]) -> [f64; 3] {
    let l = dot(a, a).sqrt();
    a.map(|x| x / l)
}

/// The cap has one factor, on its `v = 0` side; with it the surface is `A + λ R` over the
/// band, and `m~` is along `S_u x S_v` inside it and finite on the side, along the cap's
/// normal there.
#[test]
fn a_smooth_pole_is_factored_and_the_factor_gives_the_surface_and_its_normal() {
    let s = polar_cap();
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    let p = &poles[0];
    assert_eq!(p.across(), ParamAxis::V);
    assert_eq!((p.band(), p.end(), p.slope()), ((0.0, 1.0), 0.0, 1.0));
    assert!(p.residual() < 1e-13, "{}", p.residual());
    let apex = [5.0, 5.0, 0.0];
    let side = [Approach::Above; 2];
    for &(u, v) in &[(0.1, 0.2), (0.5, 0.5), (0.9, 0.95), (0.3, 1e-6)] {
        let r = p.factor().point([u, v], side).unwrap();
        let l = p.lambda(v);
        let image = p.world([r[0], r[1], l * r[2]]);
        let rebuilt = [0, 1, 2].map(|k| apex[k] + l * image[k]);
        let at = s.point([u, v], side).unwrap();
        assert!(
            dot(sub(rebuilt, at), sub(rebuilt, at)).sqrt() < 1e-12,
            "{u} {v}"
        );
        let m = p.normal_at([u, v], side).unwrap();
        let j = s.jet::<1>([u, v], side).unwrap();
        let n = cross(j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
        assert!(dot(unit(m), unit(n)) > 1.0 - 1e-9, "{u} {v}");
    }
    // On the side the normal is the limit: the leaving directions lie in `z = 0`.
    for u in [0.0, 0.5, 1.0] {
        let m = unit(p.normal_at([u, 0.0], side).unwrap());
        assert!(dot(m, [0.0, 0.0, 1.0]).abs() > 1.0 - 1e-12, "{u}: {m:?}");
    }
}

/// A cone's apex is collapsed but not smooth: no factor.
#[test]
fn a_sharp_pole_has_no_factor() {
    assert!(cone().pole_factors().is_empty());
}

/// A pole factored on the high side of `u` reads as on the low side of `v`: the cap
/// transposed and reversed has its one factor across `u` at its high end.
#[test]
fn a_pole_at_the_high_end_of_u_is_factored() {
    let s = polar_cap();
    let pts = s.points();
    let ws = s.weights().unwrap();
    let mut rows: Vec<Vec<([f64; 3], f64)>> = Vec::new();
    for j in (0..3).rev() {
        rows.push(
            (0..3)
                .map(|i| (*pts.get(i, j).unwrap(), *ws.get(i, j).unwrap()))
                .collect(),
        );
    }
    let rows: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
    let t = rational(2, 2, &rows);
    let poles = t.pole_factors();
    assert_eq!(poles.len(), 1);
    let p = &poles[0];
    assert_eq!((p.across(), p.end(), p.slope()), (ParamAxis::U, 1.0, -1.0));
    let side = [Approach::Above; 2];
    let m = p.normal_at([0.7, 0.4], side).unwrap();
    let j = t.jet::<1>([0.7, 0.4], side).unwrap();
    let n = cross(j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
    assert!(dot(unit(m), unit(n)) > 1.0 - 1e-9);
}

/// The unit sphere's octant over its north pole: rows along the longitude's quarter turn,
/// columns from the pole (`v = 0`) down to the equator, exact.
fn sphere_octant() -> NurbsSurface<3> {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    rational(
        2,
        2,
        &[
            &[
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            &[
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            &[
                ([0.0, 0.0, 1.0], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ],
    )
}

/// Row `PF2382` (Reader A): over the sphere's pole the height over the tangent plane over the
/// squared distance in it is `1 / (1 + sqrt(1 - ρ²))`, exactly `1/2` at the pole. Every
/// sampled point of each box has its quotient and its direction in the plane in the box's
/// reading, the box at the pole reads `1/2` within its width, and a box off the band reads
/// nothing.
#[test]
fn the_plane_reading_over_a_pole_holds_the_height_over_the_squared_distance() {
    use scx_num::interval::Ivl;
    let s = sphere_octant();
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    let p = &poles[0];
    let [e1, e2, n] = p.frame();
    assert!(dot(n, [0.0, 0.0, 1.0]).abs() > 1.0 - 1e-12);
    let side = [Approach::Above; 2];
    let apex = [0.0, 0.0, 1.0];
    let steps = 8;
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| k as f64 / steps as f64;
    for i in 0..steps {
        for j in 0..steps / 2 {
            let (u, v) = ([at(i), at(i + 1)], [at(j) * 0.5, at(j + 1) * 0.5]);
            let read = p
                .plane_reading_over([Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])], side)
                .unwrap();
            for a in 0..=4 {
                for b in 0..=4 {
                    let uu = u[0] + (u[1] - u[0]) * f64::from(a) / 4.0;
                    let vv = v[0] + (v[1] - v[0]) * f64::from(b) / 4.0;
                    if vv == 0.0 {
                        continue;
                    }
                    let d = sub(s.point([uu, vv], side).unwrap(), apex);
                    let (x, y, h) = (dot(d, e1), dot(d, e2), dot(d, n));
                    let rho2 = x * x + y * y;
                    let q = h / rho2;
                    let truth = 1.0 / (1.0 + (1.0 - rho2).sqrt());
                    assert!((q.abs() - truth).abs() < 1e-12, "{uu} {vv}: {q} {truth}");
                    // the height within `lean ρ` of `ratio ρ²`
                    let tol = 1e-12 + read.lean / rho2.sqrt();
                    assert!(read.lean < 1e-12, "{:?}", read.lean);
                    assert!(
                        read.ratio.lo - tol <= q && q <= read.ratio.hi + tol,
                        "{uu} {vv}: {q} {:?}",
                        read.ratio
                    );
                    let tol = 1e-12;
                    // the direction: (x, y) is a positive multiple of a point of `along`
                    let l = rho2.sqrt();
                    let [ax, ay] = read.along;
                    let lam = p.lambda(vv);
                    assert!(
                        ax.lo - tol <= x / lam
                            && x / lam <= ax.hi + tol
                            && ay.lo - tol <= y / lam
                            && y / lam <= ay.hi + tol,
                        "{uu} {vv}: {l}"
                    );
                }
            }
        }
    }
    // at the pole the quotient is the curvature's half, 1/2, and the reading tightens with the
    // box along the side (the natural extension of a rational: its width falls with the box's)
    let mut last = f64::INFINITY;
    for (k, w) in [
        (4, 0.0625),
        (6, 0.015_625),
        (8, 0.003_906_25),
        (10, 0.000_976_562_5),
    ] {
        let read = p
            .plane_reading_over([Ivl::new(0.5, 0.5 + w), Ivl::new(0.0, 0.0)], side)
            .unwrap();
        let r = read.ratio;
        assert!(r.lo <= 0.5 + 1e-12 && 0.5 - 1e-12 <= r.hi, "{k}: {r:?}");
        let width = r.hi - r.lo;
        assert!(width < last, "{k}: {r:?}");
        last = width;
    }
    assert!(last < 0.05, "{last}");
    assert!(
        p.plane_reading_over([Ivl::new(0.0, 1.0), Ivl::new(0.5, 2.0)], side)
            .is_none()
    );
}

/// Row `PF2382`: over boxes of the sphere octant's band, `m~` enclosed holds the factor's
/// own `m~` at every sampled point, which there is along the sphere's normal (the point
/// itself, the unit sphere's centre at the origin), and is kept from zero along it, on the
/// side too.
#[test]
fn the_reduced_normal_over_a_pole_holds_the_normal_and_its_limit() {
    use scx_num::interval::Ivl;
    let s = sphere_octant();
    let p = &s.pole_factors()[0];
    let side = [Approach::Above; 2];
    let steps = 8;
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| k as f64 / steps as f64;
    for i in 0..steps {
        for j in 0..steps / 2 {
            let (u, v) = ([at(i), at(i + 1)], [at(j) * 0.25, at(j + 1) * 0.25]);
            let m = p
                .reduced_over([Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])], side)
                .unwrap();
            for a in 0..=4 {
                for b in 0..=4 {
                    let uu = u[0] + (u[1] - u[0]) * f64::from(a) / 4.0;
                    let vv = v[0] + (v[1] - v[0]) * f64::from(b) / 4.0;
                    let mf = p.normal_at([uu, vv], side).unwrap();
                    for (x, e) in mf.iter().zip(m) {
                        assert!(e.lo - 1e-12 <= *x && *x <= e.hi + 1e-12, "{uu} {vv}");
                    }
                    let pt = s.point([uu, vv], side).unwrap();
                    let c = cross(mf, pt);
                    assert!(dot(c, c).sqrt() < 1e-9 * dot(mf, mf).sqrt(), "{uu} {vv}");
                    let along =
                        m[0] * Ivl::from(pt[0]) + m[1] * Ivl::from(pt[1]) + m[2] * Ivl::from(pt[2]);
                    assert!(along.lo > 0.0 || along.hi < 0.0, "{uu} {vv}: {along:?}");
                }
            }
        }
    }
}

/// Row `PF2382`: a side whose control points are one point only to the tolerance is factored
/// (the offset reads it), but its readings over boxes are not given: the true surface is not
/// `A + λ R` there, its height has a part that does not vanish at the pole.
#[test]
fn a_pole_collapsed_only_to_the_tolerance_is_not_read_over_boxes() {
    use scx_num::interval::Ivl;
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let up = 1.0 + f64::EPSILON;
    let s = rational(
        2,
        2,
        &[
            &[
                ([0.0, 0.0, 1.0], 1.0),
                ([1.0, 0.0, 1.0], c),
                ([1.0, 0.0, 0.0], 1.0),
            ],
            &[
                ([0.0, 0.0, 1.0], c),
                ([1.0, 1.0, 1.0], c * c),
                ([1.0, 1.0, 0.0], c),
            ],
            &[
                ([0.0, 0.0, up], 1.0),
                ([0.0, 1.0, 1.0], c),
                ([0.0, 1.0, 0.0], 1.0),
            ],
        ],
    );
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    let box_ = [Ivl::new(0.25, 0.5), Ivl::new(0.0, 0.125)];
    let side = [Approach::Above; 2];
    assert!(poles[0].plane_reading_over(box_, side).is_none());
    assert!(poles[0].reduced_over(box_, side).is_none());
}

/// Row `PF2382` (review finding 4): with two spans across, the factor is of the band's rows
/// as knot insertion recomputes them, rounded, not of the face's own: the pole is factored but
/// its readings over boxes are not given. One span across (the octant itself) they are.
#[test]
fn a_pole_with_more_than_one_span_across_is_not_read_over_boxes() {
    use scx_num::interval::Ivl;
    let s = sphere_octant().insert_knot(ParamAxis::V, 0.5, 1).unwrap();
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    let box_ = [Ivl::new(0.25, 0.5), Ivl::new(0.0, 0.125)];
    let side = [Approach::Above; 2];
    assert!(poles[0].plane_reading_over(box_, side).is_none());
    assert!(poles[0].reduced_over(box_, side).is_none());
    let one = &sphere_octant().pole_factors()[0];
    assert!(one.plane_reading_over(box_, side).is_some());
    assert!(one.reduced_over(box_, side).is_some());
}

/// Row `PF2382` (review finding 8): `|P|²` is an even square, so a box whose `P_x` straddles
/// zero is read where `P_y` is kept from it (the octant's `u = 1` end leaves along `e1` or
/// `e2` alone, by the frame).
#[test]
fn the_plane_reading_reads_a_box_whose_direction_straddles_an_axis() {
    use scx_num::interval::Ivl;
    let p = &sphere_octant().pole_factors()[0];
    let side = [Approach::Above; 2];
    for u in [Ivl::new(0.0, 0.0625), Ivl::new(0.9375, 1.0)] {
        let r = p
            .plane_reading_over([u, Ivl::new(0.0, 0.125)], side)
            .unwrap();
        let [ax, ay] = r.along;
        assert!(
            ax.lo <= 0.0 && 0.0 <= ax.hi || ay.lo <= 0.0 && 0.0 <= ay.hi,
            "{r:?}"
        );
    }
}

/// Setback3's corner patch (row `PF2377`, its face 9 as scx-blend builds it): a rational
/// biquadratic whose `v = 1` side is the point (4, 4, 20) in the Cartesian net, weights
/// `[1, 1/sqrt 2, 1]` on that side.
fn setback3_patch() -> NurbsSurface<3> {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let e = 4.440_892_098_500_626e-16;
    let a = ([4.0, 4.0, 20.0], 1.0);
    rational(
        2,
        2,
        &[
            &[([3.0, 0.0, 16.0], 1.0), ([3.0, 0.0, 20.0], c), a],
            &[
                ([e, e, 16.0], c),
                ([e, e, 20.0], c * c),
                ([4.0, 4.0, 20.0], c),
            ],
            &[([0.0, 3.0, 16.0], 1.0), ([0.0, 3.0, 20.0], c), a],
        ],
    )
}

/// Row `PF2382` (the 12-09 ruling): a side that is one point in the Cartesian net is an exact
/// pole of the surface `(P, w)` though its stored `fl(A w)` round (setback3's
/// `20 / sqrt 2` does). The pole is read over boxes, its apex is that point, and the stored
/// surface lies within [`PoleFactor::stored_gap`], a few ulps, of the one read: every sampled
/// point's height over the plane lies within the reading, `lean ρ` and that gap.
#[test]
fn a_side_one_point_in_the_cartesian_net_is_an_exact_pole() {
    use scx_num::interval::Ivl;
    let s = setback3_patch();
    // the stored homogeneous side row is not `A w` exactly
    let ws = s.weighted_points().unwrap();
    assert!(
        scx_num::eft::fma(
            -20.0,
            core::f64::consts::FRAC_1_SQRT_2,
            ws.get(1, 2).unwrap()[2]
        ) != 0.0
    );
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    let p = &poles[0];
    assert_eq!(p.apex(), [4.0, 4.0, 20.0]);
    assert_eq!(p.across(), ParamAxis::V);
    let gap = p.stored_gap().unwrap();
    assert!(gap > 0.0 && gap < 1e-13, "{gap}");
    let [e1, e2, n] = p.frame();
    let side = [Approach::Above, Approach::Below];
    let steps = 8;
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| k as f64 / steps as f64;
    for i in 0..steps {
        for j in 0..steps / 2 {
            let (u, v) = (
                [at(i), at(i + 1)],
                [1.0 - at(j + 1) * 0.5, 1.0 - at(j) * 0.5],
            );
            let bx = [Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])];
            let read = p.plane_reading_over(bx, side).unwrap();
            assert!(p.reduced_over(bx, side).is_some());
            assert!(read.lean < 1e-12, "{}", read.lean);
            for a in 0..=4 {
                for b in 0..=4 {
                    let uu = u[0] + (u[1] - u[0]) * f64::from(a) / 4.0;
                    let vv = v[0] + (v[1] - v[0]) * f64::from(b) / 4.0;
                    if vv > 1.0 - 1.0 / 64.0 {
                        continue;
                    }
                    let d = sub(s.point([uu, vv], side).unwrap(), [4.0, 4.0, 20.0]);
                    let (x, y, h) = (dot(d, e1), dot(d, e2), dot(d, n));
                    let rho2 = x * x + y * y;
                    let rho = rho2.sqrt();
                    let q = h / rho2;
                    let tol = 1e-12 + (read.lean * rho + 4.0 * gap) / rho2;
                    assert!(
                        read.ratio.lo - tol <= q && q <= read.ratio.hi + tol,
                        "{uu} {vv}: {q} {:?}",
                        read.ratio
                    );
                }
            }
        }
    }
}

/// The frame stays right-handed whichever way the surface's normal points (row `PF2462`):
/// the cap and the cap with `u` reversed have opposite normals, one of them turned from the
/// axis the frame is built on, and both read `e1 x e2 = n`, with the factor still giving the
/// surface.
#[test]
fn a_pole_s_frame_is_right_handed_whichever_way_its_normal_points() {
    let s = polar_cap();
    let pts = s.points();
    let ws = s.weights().unwrap();
    let rows: Vec<Vec<([f64; 3], f64)>> = (0..3)
        .rev()
        .map(|i| {
            (0..3)
                .map(|j| (*pts.get(i, j).unwrap(), *ws.get(i, j).unwrap()))
                .collect()
        })
        .collect();
    let rows: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
    let t = rational(2, 2, &rows);
    let side = [Approach::Above; 2];
    let mut normals = Vec::new();
    for net in [&s, &t] {
        let poles = net.pole_factors();
        assert_eq!(poles.len(), 1);
        let p = &poles[0];
        let [e1, e2, n] = p.frame();
        assert!(dot(cross(e1, e2), n) > 1.0 - 1e-12, "{:?}", p.frame());
        for &(u, v) in &[(0.1, 0.2), (0.5, 0.5), (0.9, 0.95)] {
            let r = p.factor().point([u, v], side).unwrap();
            let l = p.lambda(v);
            let image = p.world([r[0], r[1], l * r[2]]);
            let rebuilt = [0, 1, 2].map(|k| [5.0, 5.0, 0.0][k] + l * image[k]);
            let at = net.point([u, v], side).unwrap();
            assert!(
                dot(sub(rebuilt, at), sub(rebuilt, at)).sqrt() < 1e-12,
                "{u} {v}"
            );
        }
        normals.push(n);
    }
    assert!(dot(normals[0], normals[1]) < -1.0 + 1e-12, "{normals:?}");
}
