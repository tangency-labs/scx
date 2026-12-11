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
                    // `m` is in the frame
                    let in_frame = |x: [f64; 3]| p.frame().map(|e| dot(x, e));
                    for (x, e) in in_frame(mf).iter().zip(m) {
                        assert!(e.lo - 1e-12 <= *x && *x <= e.hi + 1e-12, "{uu} {vv}");
                    }
                    let pt = s.point([uu, vv], side).unwrap();
                    let c = cross(mf, pt);
                    assert!(dot(c, c).sqrt() < 1e-9 * dot(mf, mf).sqrt(), "{uu} {vv}");
                    let f = in_frame(pt);
                    let along =
                        m[0] * Ivl::from(f[0]) + m[1] * Ivl::from(f[1]) + m[2] * Ivl::from(f[2]);
                    assert!(along.lo > 0.0 || along.hi < 0.0, "{uu} {vv}: {along:?}");
                }
            }
        }
    }
}

/// Every sampled point of `s` over a grid of boxes of `p`'s band, the first `frac` of the band
/// from the side, lies within the box's readings (row `PF2515`): its height over the pole's
/// plane within `ratio ρ² + lean ρ` of the surface read, moved by at most
/// [`super::PoleFactor::face_gap`] in each of its distance and its height; `m~` is read over
/// every box. Returns the largest `lean` read.
fn readings_hold(s: &NurbsSurface<3>, p: &super::PoleFactor, frac: f64) -> f64 {
    use scx_num::interval::Ivl;
    let gap = p.face_gap().unwrap();
    let [e1, e2, n] = p.frame();
    let apex = p.apex();
    let (b0, b1) = p.band();
    let high = p.end() == b1;
    let dom = s.domain();
    let (lo, hi) = match p.across() {
        ParamAxis::U => (dom.y_min(), dom.y_max()),
        ParamAxis::V => (dom.x_min(), dom.x_max()),
    };
    let into = if high {
        Approach::Below
    } else {
        Approach::Above
    };
    let steps = 8;
    let mut most = 0.0_f64;
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| k as f64 / steps as f64;
    for i in 0..steps {
        for j in 0..steps / 2 {
            let along = [lo + (hi - lo) * at(i), lo + (hi - lo) * at(i + 1)];
            let w = (b1 - b0) * frac;
            let across = if high {
                [b1 - w * at(j + 1) * 2.0, b1 - w * at(j) * 2.0]
            } else {
                [b0 + w * at(j) * 2.0, b0 + w * at(j + 1) * 2.0]
            };
            let (bx, side) = match p.across() {
                ParamAxis::U => (
                    [Ivl::new(across[0], across[1]), Ivl::new(along[0], along[1])],
                    [into, Approach::Above],
                ),
                ParamAxis::V => (
                    [Ivl::new(along[0], along[1]), Ivl::new(across[0], across[1])],
                    [Approach::Above, into],
                ),
            };
            let read = p.plane_reading_over(bx, side).unwrap();
            assert!(p.reduced_over(bx, side).is_some());
            most = most.max(read.lean);
            let kmax = read.ratio.mag();
            for a in 0..=4 {
                for b in 0..=4 {
                    let t = along[0] + (along[1] - along[0]) * f64::from(a) / 4.0;
                    let c = across[0] + (across[1] - across[0]) * f64::from(b) / 4.0;
                    if c == p.end() {
                        continue;
                    }
                    let uv = match p.across() {
                        ParamAxis::U => [c, t],
                        ParamAxis::V => [t, c],
                    };
                    let d = sub(s.point(uv, side).unwrap(), apex);
                    let (x, y, h) = (dot(d, e1), dot(d, e2), dot(d, n));
                    let rho = (x * x + y * y).sqrt();
                    // the surface read is within `gap` of the point: its distance and height
                    let far = rho + gap;
                    let tol = 1e-12 + gap + read.lean * far + kmax * (far * far - rho * rho);
                    let (r_lo, r_hi) = (read.ratio.lo * rho * rho, read.ratio.hi * rho * rho);
                    assert!(
                        r_lo.min(r_hi) - tol <= h && h <= r_lo.max(r_hi) + tol,
                        "{uv:?}: {h} {:?} rho {rho} lean {} gap {gap}",
                        read.ratio,
                        read.lean
                    );
                }
            }
        }
    }
    most
}

/// Row `PF2515` (on purpose, replacing PF2382's "not read" test): a side whose control points
/// are one point only to the tolerance is read over boxes, the side's spread carried as the
/// face's gap from the surface read ([`super::PoleFactor::face_gap`]), a few ulps: the true
/// surface is `A + λ R` plus the zeroed side coefficient's term, which does not vanish at the
/// pole but is that small.
#[test]
fn a_pole_collapsed_only_to_the_tolerance_is_read_within_its_spread() {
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
    let gap = poles[0].face_gap().unwrap();
    assert!(gap > 0.0 && gap < 1e-14, "{gap}");
    let lean = readings_hold(&s, &poles[0], 0.5);
    assert!(lean < 1e-12, "{lean}");
}

/// Row `PF2515` (on purpose, replacing PF2382's review finding 4 test): with two spans
/// across, the band's rows are knot insertion's, rounded; the pole is read over the band with
/// the insertion bound as the face's gap, a few ulps. One span across (the octant itself)
/// the gap is zero.
#[test]
fn a_pole_with_more_than_one_span_across_is_read_within_the_insertion_bound() {
    let s = sphere_octant().insert_knot(ParamAxis::V, 0.5, 1).unwrap();
    let poles = s.pole_factors();
    assert_eq!(poles.len(), 1);
    assert_eq!(poles[0].band(), (0.0, 0.5));
    let gap = poles[0].face_gap().unwrap();
    assert!(gap > 0.0 && gap < 1e-13, "{gap}");
    let lean = readings_hold(&s, &poles[0], 1.0);
    assert!(lean < 1e-12, "{lean}");
    let one = &sphere_octant().pole_factors()[0];
    assert_eq!(one.face_gap(), Some(0.0));
}

/// Row `PF2515`: a fan leaning off its plane by `δ` (the octant's middle row lifted at its
/// first column off the pole) has no smooth factor, the pin's `gamma(64)` rule, but a leaning
/// one: its readings hold every sampled point, the part off the plane in `lean`, which is of
/// the order of `δ` over the leaving directions' length and vanishes with `δ`.
#[test]
fn a_leaning_fan_is_factored_for_readers_of_the_residual() {
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let lifted = |d: f64| {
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
                    ([1.0, 1.0, 1.0 + d], c * c),
                    ([1.0, 1.0, 0.0], c),
                ],
                &[
                    ([0.0, 0.0, 1.0], 1.0),
                    ([0.0, 1.0, 1.0], c),
                    ([0.0, 1.0, 0.0], 1.0),
                ],
            ],
        )
    };
    let mut last = f64::INFINITY;
    for d in [1e-4, 1e-6] {
        let s = lifted(d);
        assert!(s.pole_factors().is_empty(), "{d}");
        let poles = s.leaning_pole_factors();
        assert_eq!(poles.len(), 1, "{d}");
        assert!(poles[0].residual() >= 0.5 * d * c * c, "{d}");
        let lean = readings_hold(&s, &poles[0], 0.5);
        assert!(lean > 0.0 && lean < 64.0 * d, "{d}: {lean}");
        assert!(lean < last, "{d}: {lean}");
        last = lean;
    }
    // the plane fan is the same either way
    let p = &sphere_octant().leaning_pole_factors()[0];
    assert_eq!(p, &sphere_octant().pole_factors()[0]);
}

/// Row `PF2515`: a cone's apex is factored as a leaning fan; its readings, certified, still
/// hold every sampled point, the half-angle in `lean` (at least `sin` of the leaving
/// directions' largest angle off the widest pair's plane).
#[test]
fn a_cone_apex_leaning_reading_holds_its_points() {
    let s = cone();
    assert!(s.pole_factors().is_empty());
    let poles = s.leaning_pole_factors();
    assert_eq!(poles.len(), 1);
    let lean = readings_hold(&s, &poles[0], 1.0);
    assert!(lean > 0.1, "{lean}");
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
/// surface lies within [`PoleFactor::face_gap`], a few ulps, of the one read: every sampled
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
    let gap = p.face_gap().unwrap();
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

/// A fan whose leaving directions all but stop turning at both ends of its side (row
/// `PF2515`, the shape of rig 1207's corner patch F10): `S = v d(u) + v² e_z` over the
/// origin, `d` turning from `x` to `y` along a smoothstep whose end slopes are `3 ε`.
fn stalling_fan() -> NurbsSurface<3> {
    let eps = 1e-6;
    let rows: Vec<Vec<([f64; 3], f64)>> = [0.0, eps, 1.0 - eps, 1.0]
        .iter()
        .map(|&t| {
            let d = [1.0 - t, t, 0.0];
            vec![
                ([0.0; 3], 1.0),
                (d.map(|x| 0.5 * x), 1.0),
                ([d[0], d[1], 1.0], 1.0),
            ]
        })
        .collect();
    let refs: Vec<&[([f64; 3], f64)]> = rows.iter().map(Vec::as_slice).collect();
    rational(3, 2, &refs)
}

/// Row `PF2515`: over a box at an end of the side, read about its corner there, `m~` is
/// held at every sampled point, the corner included, and kept from the pole's plane, which
/// the form about the box's middle does not do; a box whose `along` is not one of its ends
/// is not read about it.
#[test]
fn a_box_at_an_end_of_the_side_is_read_about_its_corner() {
    use scx_num::interval::Ivl;
    let s = stalling_fan();
    let p = &s.pole_factors()[0];
    assert_eq!(p.across(), ParamAxis::V);
    let side = [Approach::Above; 2];
    let in_frame = |x: [f64; 3]| p.frame().map(|e| dot(x, e));
    let w = 1.0 / 16.0;
    for (t, u) in [(0.0, [0.0, w]), (1.0, [1.0 - w, 1.0])] {
        let uv = [Ivl::new(u[0], u[1]), Ivl::new(0.0, 1.0 / 16.0)];
        let c = p.reduced_about_corner(uv, side, t).unwrap();
        let m = c.sum();
        assert!(
            m[2].lo > 0.0 || m[2].hi < 0.0,
            "{t}: {m:?} {:?}",
            p.reduced_over(uv, side)
        );
        for a in 0..=8 {
            for b in 0..=8 {
                let uu = u[0] + (u[1] - u[0]) * f64::from(a) / 8.0;
                let vv = f64::from(b) / 128.0;
                let mf = in_frame(p.normal_at([uu, vv], side).unwrap());
                for (x, e) in mf.iter().zip(m) {
                    assert!(e.lo - 1e-15 <= *x && *x <= e.hi + 1e-15, "{uu} {vv}");
                }
            }
        }
        let middle = p.reduced_over(uv, side).unwrap();
        assert!(middle[2].lo < 0.0 && middle[2].hi > 0.0, "{t}: {middle:?}");
        assert!(p.reduced_about_corner(uv, side, 0.5).is_none());
    }
}

/// Row `PF2850`: a factor read about another point (two faces' poles a few ulps apart, read
/// over one): its readings are the factor's own, and the face lies within its gap of the
/// surface read about the new point, the move's length added: every sampled point's height
/// over the plane about the moved pole lies within the reading, `lean ρ` and that gap.
#[test]
fn a_factor_moved_to_another_pole_carries_the_move_in_its_gap() {
    let s = sphere_octant();
    let poles = s.pole_factors();
    let Some(p) = poles.first() else {
        panic!("the octant's pole")
    };
    let a = p.apex();
    let delta = [3e-7, -4e-7, 1.2e-6];
    let to = [a[0] + delta[0], a[1] + delta[1], a[2] + delta[2]];
    let Some(q) = p.moved_to(to) else {
        panic!("a finite move")
    };
    assert_eq!(q.apex(), to);
    assert_eq!(q.frame(), p.frame());
    let (Some(g0), Some(g1)) = (p.face_gap(), q.face_gap()) else {
        panic!("the gaps")
    };
    let len = dot(delta, delta).sqrt();
    assert!(
        g1 >= g0 + len && g1 <= g0 + 1.001 * len,
        "{g0:e} {g1:e} {len:e}"
    );
    readings_hold(&s, &q, 0.5);
    // Not moved: the factor as it was.
    let Some(same) = p.moved_to(a) else {
        panic!("no move")
    };
    assert_eq!(same.face_gap(), p.face_gap());
}
