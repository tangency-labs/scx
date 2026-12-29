// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector};

use super::{cross, dot};
use crate::{Boundary, Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SideOrigin};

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
/// It is no smooth pole, whose factor gives the normal (row `PF7215`): a box's reader asks for
/// the leaning factor.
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
    assert!(s.pole_factors().is_empty());
    let poles = s.leaning_pole_factors();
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

/// Sides `2^-48` long whose points agree to rounding are no poles (row `PF7215`): on
/// `(x + u f(v), v, 0)`, `f(v) = 2^-48 - 2^-23 v + 4 v^2 > 0`, the normal is `+z` on the side and
/// a pole's limit there `-z`, at `x = 1` and, the points nearer in roundings, at `x = 4`; on
/// `(1 + u (a + v), v, 1 + a u)`, `a = 2^-48`, the normal at the corner is `(-1, 0, 1) / sqrt 2`
/// and the limit `z`. Whichever side of the net it is; a side of one point is a pole still.
#[test]
fn a_very_short_side_is_no_pole() {
    let (a, b) = (16.0 * f64::EPSILON, -f64::from(f32::EPSILON));
    let strip = |x: f64, a: f64| {
        let f = [a, a + 0.5 * b, a + b + 4.0];
        let row = |u: f64| [0, 1, 2].map(|j| [x + u * f[j], [0.0, 0.5, 1.0][j], 0.0]);
        polynomial(1, 2, [row(0.0), row(1.0)].concat())
    };
    let leaning = |a: f64| {
        let pts = vec![
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0 + a, 0.0, 1.0 + a],
            [2.0 + a, 1.0, 1.0 + a],
        ];
        polynomial(1, 1, pts)
    };
    let factors = |s: &NurbsSurface<3>| {
        [
            s.clone(),
            s.reversed(ParamAxis::V),
            s.swapped(),
            s.swapped().reversed(ParamAxis::U),
        ]
        .map(|s| s.pole_factors().len())
    };
    for (what, short, pole) in [
        ("x = 1", strip(1.0, a), strip(1.0, 0.0)),
        ("x = 4", strip(4.0, a), strip(4.0, 0.0)),
        ("leaning", leaning(a), leaning(0.0)),
    ] {
        assert_eq!(factors(&short), [0; 4], "{what}");
        assert_eq!(factors(&pole), [1; 4], "{what}");
    }
}

/// A Bezier net from Cartesian points, rows along `u`.
fn polynomial(du: usize, dv: usize, pts: Vec<[f64; 3]>) -> NurbsSurface<3> {
    let k = |d: usize| {
        let mut t = vec![0.0; d + 1];
        t.extend(vec![1.0; d + 1]);
        KnotVector::new(d, t).unwrap()
    };
    NurbsSurface::new(k(du), k(dv), Net::new(du + 1, dv + 1, pts).unwrap(), None).unwrap()
}

/// A rational net of two spans across whose band rounds onto one point (row `PF7215`): with
/// `A = 1.5 + 3 e`, `e = 2^-52`, the side's points are `(0, 0, A)` of weight 1 and
/// `(0, 0, 1.5 + 2 e)` of weight 1.5, whose stored `z w` rounds to `2.25 + 4 e` and divided again
/// to `A`. The net's own side is an edge down `z`, its normal at the low corner `x`, a pole's limit
/// there `z`: no pole, whichever side of the net it is. With both points at `A` it is one.
#[test]
fn a_side_the_cut_band_rounds_onto_one_point_is_no_pole() {
    let e = f64::EPSILON;
    let a = 1.5 + 3.0 * e;
    let net = |second: f64| {
        let pts = vec![
            [0.0, 0.0, a],
            [0.0, 1.0, a],
            [0.0, 2.0, a],
            [0.0, 0.0, second],
            [1.0, 1.0, a],
            [1.0, 2.0, a],
        ];
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
            Net::new(2, 3, pts).unwrap(),
            Some(Net::new(2, 3, vec![1.0, 1.0, 1.0, 1.5, 1.0, 1.0]).unwrap()),
        )
        .unwrap()
    };
    let s = net(1.5 + 2.0 * e);
    let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let band = s.restrict(&uv).unwrap();
    assert_eq!(band.points().get(0, 0), band.points().get(1, 0));
    assert_ne!(s.points().get(0, 0), s.points().get(1, 0));
    let factors = |s: &NurbsSurface<3>| {
        [
            s.clone(),
            s.reversed(ParamAxis::V),
            s.swapped(),
            s.swapped().reversed(ParamAxis::U),
        ]
        .map(|s| s.pole_factors().len())
    };
    assert_eq!(factors(&s), [0; 4]);
    assert_eq!(factors(&net(a)), [1; 4]);
}

/// A bilinear net given by its homogeneous points whose quotients on a side are one point (row
/// `PF7215`): with `A = 1.25 + e`, `e = 2^-52`, `(0, 0, A)` of weight 1 and the numerator
/// `1.875 + e` of weight 1.5, a height of `1.25 + 2 e / 3` that divides to `A`. No point `A` of that
/// weight gives the numerator, which would be `1.875 + 2 e`: the side is an edge, no pole. With that
/// numerator the net is the one of equal points, and has one.
#[test]
fn a_side_whose_quotients_alone_are_one_point_is_no_pole() {
    let e = f64::EPSILON;
    let a = 1.25 + e;
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = |second: f64| {
        let pts = vec![
            [0.0, 0.0, a],
            [0.0, 1.0, a],
            [0.0, 0.0, second],
            [1.0, 1.0, a],
        ];
        let ws = Net::new(2, 2, vec![1.0, 1.0, 1.5, 1.0]).unwrap();
        NurbsSurface::from_homogeneous(k(), k(), Net::new(2, 2, pts).unwrap(), ws).unwrap()
    };
    let factors = |s: &NurbsSurface<3>| {
        [
            s.clone(),
            s.reversed(ParamAxis::V),
            s.swapped(),
            s.swapped().reversed(ParamAxis::U),
        ]
        .map(|s| s.pole_factors().len())
    };
    let edge = net(1.875 + e);
    assert_eq!(edge.points().get(0, 0), edge.points().get(1, 0));
    assert_eq!(factors(&edge), [0; 4]);
    assert_eq!(factors(&net(1.875 + 2.0 * e)), [1; 4]);
}

/// A side whose stored homogeneous points are proportional exactly is a pole though its control
/// points times their weights are not those (row `PF7215`): with `X = 1.875 + e`, `e = 2^-52`, both
/// of `(0, 0, X)` and weight 1.5, or one of them doubled, divide to `1.25 + e`, whose product with
/// 1.5 rounds to `1.875 + 2 e`. The patch lies in one plane `z`; the residual holds the apex' own
/// rounding times the largest weight.
#[test]
fn a_side_of_proportional_homogeneous_points_is_a_pole() {
    let e = f64::EPSILON;
    let x = 1.875 + e;
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    for m in [1.0, 2.0] {
        let pts = vec![
            [0.0, 0.0, x],
            [0.0, 3.0, 2.0 * x],
            [0.0, 0.0, m * x],
            [3.0, 3.0, 2.0 * x],
        ];
        let ws = Net::new(2, 2, vec![1.5, 3.0, 1.5 * m, 3.0]).unwrap();
        let s = NurbsSurface::from_homogeneous(k(), k(), Net::new(2, 2, pts).unwrap(), ws).unwrap();
        assert_eq!(s.points().get(0, 0), Some(&[0.0, 0.0, 1.25 + e]));
        for s in [
            s.clone(),
            s.reversed(ParamAxis::V),
            s.swapped(),
            s.swapped().reversed(ParamAxis::U),
        ] {
            let poles = s.pole_factors();
            assert_eq!(poles.len(), 1, "{m}");
            let r = poles[0].residual();
            assert!(r >= e && r < 1e-13, "{m}: {r}");
        }
    }
}

/// A ball's octant off the origin, its pole a side of one point, is cut, given a knot or raised
/// along that side or across it, and has its pole still (row `PF7215`): the side is one point
/// after the edit too, and the surface where it was. A side that is an edge a rounding long is not
/// made a pole by an edit.
#[test]
fn an_edit_keeps_a_pole_a_pole() {
    use ParamAxis::{U, V};
    let ball = sphere_octant();
    let moved = ball
        .points()
        .map(|p| [0, 1, 2].map(|k| [31.7, -84.3, 12.9][k] + 7.3 * p[k]));
    let s = NurbsSurface::new(
        ball.knot_vector(U).clone(),
        ball.knot_vector(V).clone(),
        moved,
        ball.weights().cloned(),
    )
    .unwrap();
    let edits = |s: &NurbsSurface<3>| {
        let (low, high) = s.split(U, 0.3).unwrap();
        vec![
            low.split(U, 0.17).unwrap().1,
            low,
            high,
            s.split(V, 0.4).unwrap().0,
            s.insert_knot(U, 0.3, 1).unwrap(),
            s.elevate(U, 1).unwrap(),
            s.elevate(V, 1).unwrap(),
        ]
    };
    let side = [Approach::Above; 2];
    for (k, e) in edits(&s).iter().enumerate() {
        for e in [e.clone(), e.swapped()] {
            assert_eq!(e.pole_factors().len(), 1, "edit {k}");
        }
        let over = e.domain();
        for (a, b) in [(0.0, 0.0), (0.4, 0.0), (0.4, 0.7), (1.0, 1.0)] {
            let at = [
                over.x_min() + a * (over.x_max() - over.x_min()),
                over.y_min() + b * (over.y_max() - over.y_min()),
            ];
            let (p, q) = (e.point(at, side), s.point(at, side));
            let d = sub(p.unwrap(), q.unwrap());
            assert!(dot(d, d).sqrt() < 1e-12, "edit {k} at {a} {b}: {d:?}");
        }
    }
    let up = |x: f64| x + x.abs() * f64::EPSILON;
    let mut n = 0;
    let edge = s.points().map(|&[x, y, z]| {
        n += 1;
        [x, y, if n == 4 { up(z) } else { z }]
    });
    let edge = NurbsSurface::new(
        s.knot_vector(U).clone(),
        s.knot_vector(V).clone(),
        edge,
        s.weights().cloned(),
    )
    .unwrap();
    assert!(edge.pole_factors().is_empty());
    for (k, e) in edits(&edge).iter().enumerate() {
        assert!(e.pole_factors().is_empty(), "edit {k} of an edge");
    }
}

/// A net whose side is one point in its proportional homogeneous points alone
/// ([`a_side_of_proportional_homogeneous_points_is_a_pole`]) keeps its pole when it is cut, given a
/// knot or raised, along that side or across it, and again in a second edit (row `PF7215`). Of
/// the net whose quotients alone are one point ([`a_side_whose_quotients_alone_are_one_point_is_no_pole`])
/// no edit that keeps the side whole or its second end makes a pole. The cut to its first half has
/// one: that is, number for number, the net of two equal points `1.25 + e` of weights 1 and 1.25.
#[test]
fn an_edit_keeps_a_pole_of_proportional_homogeneous_points() {
    use ParamAxis::{U, V};
    let e = f64::EPSILON;
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = |rows: [([f64; 3], f64); 4]| {
        let pts = Net::new(2, 2, rows.iter().map(|r| r.0).collect()).unwrap();
        let ws = Net::new(2, 2, rows.iter().map(|r| r.1).collect()).unwrap();
        NurbsSurface::from_homogeneous(k(), k(), pts, ws).unwrap()
    };
    let edits = |s: &NurbsSurface<3>| {
        let (low, high) = s.split(U, 0.5).unwrap();
        vec![
            low,
            high.clone(),
            high.split(U, 0.7).unwrap().0,
            s.insert_knot(U, 0.5, 1).unwrap(),
            s.elevate(U, 1).unwrap(),
            s.split(V, 0.4).unwrap().0,
            s.insert_knot(V, 0.4, 1).unwrap(),
            s.elevate(V, 1).unwrap(),
        ]
    };
    let factors = |s: &NurbsSurface<3>| {
        [
            s.clone(),
            s.reversed(V),
            s.swapped(),
            s.swapped().reversed(U),
        ]
        .map(|s| s.pole_factors().len())
    };
    let x = 1.875 + e;
    for m in [1.0, 2.0] {
        let s = net([
            ([0.0, 0.0, x], 1.5),
            ([0.0, 3.0, 2.0 * x], 3.0),
            ([0.0, 0.0, m * x], 1.5 * m),
            ([3.0, 3.0, 2.0 * x], 3.0),
        ]);
        for (i, t) in edits(&s).iter().enumerate() {
            assert_eq!(factors(t), [1; 4], "{m}, edit {i}");
        }
        // edited the other way up, the side is a line's end or a line of the net's other axis
        for (i, t) in edits(&s.swapped()).iter().enumerate() {
            let n = t.pole_factors().len();
            assert_eq!(n, usize::from(i > 2 || i == 0), "{m}, swapped, edit {i}");
        }
    }
    let a = 1.25 + e;
    let edge = net([
        ([0.0, 0.0, a], 1.0),
        ([0.0, 1.0, a], 1.0),
        ([0.0, 0.0, 1.875 + e], 1.5),
        ([1.0, 1.0, a], 1.0),
    ]);
    for (i, t) in edits(&edge).iter().enumerate() {
        // the piece between the ends may round onto such a net too
        if i != 2 {
            assert_eq!(factors(t), [usize::from(i == 0); 4], "edge, edit {i}");
        }
    }
}

/// An edit keeps the smooth pole of a net with two sides of one point that share a corner: `u = 0`,
/// whose limiting normal is `z`, and `v = 0`. The surface is `(x, y, X / w)`, `(x, y)` along `(2 v
/// (1 - v), v^2)`. Its stored homogeneous points are proportional alone (`X = 1.875 + e`, `w =
/// 1.5`, `e = 2^-52`), on both sides; or equal points `1.25 + 4 e` of weight 7/16 on `u = 0` and
/// proportional alone, three times as heavy at its far end, on `v = 0`. An edit along one side
/// writes the shared corner again, and `u = 0` is a pole still. `v = 0` is none, before or after:
/// the surface leaves it along one line, and what its roundings span beside that is no plane (row
/// `PF7215`).
#[test]
fn an_edit_along_one_side_keeps_the_pole_across_its_corner() {
    use ParamAxis::{U, V};
    let e = f64::EPSILON;
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    // `p` of weight `w`, and the row `u = 1` `m` times as heavy
    let net = |x: f64, w: f64, m: f64| {
        let pts = vec![
            [0.0, 0.0, x],
            [0.0, 0.0, x],
            [0.0, 0.0, x],
            [0.0, 0.0, m * x],
            [m * w, 0.0, m * x],
            [0.0, m * w, m * x],
        ];
        let ws = Net::new(2, 3, [[w; 3], [m * w; 3]].concat()).unwrap();
        NurbsSurface::from_homogeneous(k(1), k(2), Net::new(2, 3, pts).unwrap(), ws).unwrap()
    };
    let edits = |s: &NurbsSurface<3>, u: ParamAxis, v: ParamAxis| {
        let low = s.split(u, 0.5).unwrap().0;
        vec![
            s.clone(),
            low.clone(),
            low.split(u, 0.3).unwrap().0,
            s.insert_knot(u, 0.5, 1).unwrap(),
            s.elevate(u, 1).unwrap(),
            s.split(v, 0.4).unwrap().0,
            s.split(v, 0.4).unwrap().1,
            s.insert_knot(v, 0.4, 1).unwrap(),
            s.elevate(v, 1).unwrap(),
            s.insert_knot(v, 0.4, 1)
                .unwrap()
                .insert_knot(u, 0.5, 1)
                .unwrap(),
        ]
    };
    let sevenths = (1.25 + 4.0 * e) * 0.4375;
    for (what, s) in [
        ("proportional", net(1.875 + e, 1.5, 1.0)),
        ("one side heavier", net(1.875 + e, 1.5, 2.0)),
        ("equal points beside", net(sevenths, 0.4375, 3.0)),
    ] {
        for (i, t) in edits(&s, U, V).iter().enumerate() {
            let poles = t.pole_factors();
            let at = poles
                .iter()
                .map(|p| (p.across(), p.end()))
                .collect::<Vec<_>>();
            assert_eq!(at, [(U, 0.0)], "{what}, edit {i}");
        }
        for (i, t) in edits(&s.swapped(), V, U).iter().enumerate() {
            let poles = t.pole_factors();
            let at = poles
                .iter()
                .map(|p| (p.across(), p.end()))
                .collect::<Vec<_>>();
            assert_eq!(at, [(V, 0.0)], "{what}, swapped, edit {i}");
        }
    }
}

/// An edit that keeps one side's pole does not make one of the edge across from it whose quotients alone
/// are equal ([`a_side_whose_quotients_alone_are_one_point_is_no_pole`]): written as its points'
/// products like the rest of the net, that edge would be one point (row `PF8721`).
#[test]
fn a_pole_kept_closes_no_edge_across_from_it() {
    use ParamAxis::{U, V};
    let a = 1.25 + f64::EPSILON;
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let net = |second: f64| {
        let pts = vec![
            [0.0, 0.0, 0.5],
            [1.0, 0.0, 0.5],
            [0.0, 0.0, a],
            [0.0, 0.0, 0.5],
            [0.0, 1.0, 0.5],
            [0.0, 0.0, second],
        ];
        let ws = Net::new(2, 3, vec![1.0, 1.0, 1.0, 1.0, 1.0, 1.5]).unwrap();
        NurbsSurface::from_homogeneous(k(1), k(2), Net::new(2, 3, pts).unwrap(), ws).unwrap()
    };
    let ends = |s: &NurbsSurface<3>| {
        let mut at: Vec<f64> = s
            .pole_factors()
            .iter()
            .map(super::PoleFactor::end)
            .collect();
        at.sort_by(f64::total_cmp);
        at
    };
    let edge = net(1.875 + f64::EPSILON);
    assert_eq!(ends(&edge), [0.0]);
    let point = net(1.875 + 2.0 * f64::EPSILON);
    for (s, u, v) in [(edge.clone(), U, V), (edge.swapped(), V, U)] {
        assert_eq!(ends(&s.elevate(v, 1).unwrap()), [0.0]);
        assert_eq!(ends(&s.insert_knot(v, 0.4, 1).unwrap()), [0.0]);
        assert_eq!(ends(&s.split(v, 0.4).unwrap().0), [0.0]);
        assert!(ends(&s.split(v, 0.4).unwrap().1).is_empty());
        assert!(!ends(&s.elevate(u, 1).unwrap()).contains(&1.0));
    }
    // of equal points both sides are kept
    assert_eq!(ends(&point), ends(&point.elevate(V, 1).unwrap()));
}

/// The allowance of a cut counts what is lost under the normal range, and there is none where the
/// domain's length overflows (row `PF7215`).
#[test]
fn a_cuts_allowance_holds_outside_the_normal_range() {
    let net = |x: f64, end: f64| {
        let k = |t: f64| KnotVector::new(1, vec![-t, -t, t, t]).unwrap();
        let pts = vec![[x, 0.0, 0.0], [x, x, 0.0], [0.0, 0.0, x], [x, 0.0, x]];
        NurbsSurface::new(k(1.0), k(end), Net::new(2, 2, pts).unwrap(), None).unwrap()
    };
    let gap = |s: &NurbsSurface<3>| super::insertion_gap(s, 1);
    assert!(gap(&net(f64::MIN_POSITIVE, 1.0)).unwrap() >= f64::MIN_POSITIVE);
    assert!(gap(&net(1.0, 1.0)).unwrap() < 1e-14);
    assert_eq!(gap(&net(1.0, f64::MAX)), None);
}

/// Nets with a side `v = 0` of one point, all weights 1.5, their homogeneous points at the height
/// `X = 1.875 + e`, `e = 2^-52`, times `scale`, whose quotient times 1.5 is `X + e`: with an edge
/// `u = 1` whose quotients alone are equal, with `u = 1` one point too, and with one coordinate at
/// `u = 1` under the range the kept products are bounded in; and one of other weights whose pole
/// `(0.1, 0, 0)` is one point as cut at 3/4 and not as cut at 1/2 first. At a scale of `2^40` a rounding of the
/// height is `2.4e-4`.
fn nets_beside_a_pole(scale: f64) -> [(&'static str, NurbsSurface<3>); 4] {
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let e = f64::EPSILON;
    let (x, y) = ((1.875 + e) * scale, (1.875 + 2.0 * e) * scale);
    let weighted = |du: usize, dv: usize, h: Vec<[f64; 3]>, ws: Vec<f64>| {
        let ws = Net::new(du + 1, dv + 1, ws).unwrap();
        let h = Net::new(du + 1, dv + 1, h).unwrap();
        NurbsSurface::from_homogeneous(k(du), k(dv), h, ws).unwrap()
    };
    let net = |du, dv, h: Vec<_>| {
        let ws = vec![1.5; h.len()];
        weighted(du, dv, h, ws)
    };
    let edge = |last: f64| {
        let rows = [
            [[0.0, 0.0, x], [1.5, 0.0, x], [0.0, 1.5, x]],
            [[0.0, 0.0, x], [1.5, 1.5, x], [0.0, 3.0, x]],
            [[0.0, 0.0, x], [0.0, 0.0, x], [0.0, 0.0, last]],
        ];
        net(2, 2, rows.concat())
    };
    let far = net(
        1,
        1,
        vec![
            [0.0, 0.0, x],
            [1.5, 0.0, x],
            [0.0, 0.0, x],
            [1e-285, 1.5, x],
        ],
    );
    let before = weighted(
        1,
        1,
        vec![
            [0.05, 0.0, 0.0],
            [1.5, 0.0, x],
            [0.1 * 1.75, 0.0, 0.0],
            [0.0, 1.5, x],
        ],
        vec![0.5, 1.5, 1.75, 1.5],
    );
    [
        ("edge", edge(y)),
        ("point", edge(x)),
        ("range", far),
        ("cut before", before),
    ]
}

/// The weights and homogeneous points, to the bit, of the line at the low or (`last`) high end
/// across `axis`.
fn end_line(s: &NurbsSurface<3>, axis: ParamAxis, last: bool) -> Vec<[u64; 4]> {
    let (h, w) = (s.weighted_points().unwrap(), s.weights().unwrap());
    let (rows, cols) = (h.nrows(), h.ncols());
    let line: Vec<_> = match axis {
        ParamAxis::U => (0..cols)
            .map(|j| (if last { rows - 1 } else { 0 }, j))
            .collect(),
        ParamAxis::V => (0..rows)
            .map(|i| (i, if last { cols - 1 } else { 0 }))
            .collect(),
    };
    line.into_iter()
        .map(|(i, j)| {
            let [x, y, z] = *h.get(i, j).unwrap();
            [x, y, z, *w.get(i, j).unwrap()].map(f64::to_bits)
        })
        .collect::<Vec<_>>()
}

/// Both halves of a cut have number for number the same weights and homogeneous points along it (row
/// `PF8721`), though one of them cannot be written again with its pole ([`nets_beside_a_pole`]).
/// Either way up, either way round, by both cuts.
#[test]
fn both_halves_of_a_cut_have_one_curve_along_it() {
    use ParamAxis::{U, V};
    let part = |axis: ParamAxis, a: f64, b: f64| match axis {
        U => Extent2d::from_bounds(a, 0.0, b, 1.0).unwrap(),
        V => Extent2d::from_bounds(0.0, a, 1.0, b).unwrap(),
    };
    for scale in [1.0, 1_099_511_627_776.0] {
        for (what, s) in nets_beside_a_pole(scale) {
            for (s, u) in [
                (s.clone(), U),
                (s.reversed(U), U),
                (s.swapped(), V),
                (s.swapped().reversed(V), V),
            ] {
                let (a, b) = s.knot_vector(u).ends();
                for t in [0.5, 0.3].map(|t| a + t * (b - a)) {
                    for (how, (low, high)) in [
                        ("split", s.split(u, t).unwrap()),
                        (
                            "direct",
                            (
                                s.restrict_direct(&part(u, a, t)).unwrap(),
                                s.restrict_direct(&part(u, t, b)).unwrap(),
                            ),
                        ),
                    ] {
                        let (l, h) = (end_line(&low, u, true), end_line(&high, u, false));
                        assert_eq!(l, h, "{what}, {scale}, {u:?}, {t}, {how}");
                    }
                }
            }
        }
    }
}

/// Two pieces of a net that share a line have number for number the same weights and homogeneous points on
/// it wherever the ordinary cuts give them the same (row `PF8721`), and those the cuts give but where the line meets
/// a pole, though one of them has no pole to
/// keep or cannot be written again with it: of [`nets_beside_a_pole`], and of a ball's octant, its pole
/// a side of equal points, whole and with one coordinate under the range. By both restrictions, cut the
/// other way too, and where one piece is cut again beyond the shared line, before it or after. The
/// cuts give one line wherever both pieces reach it by the same ones, and else but for a rounding of the cut before it.
#[test]
fn pieces_cut_both_ways_have_one_curve_between_them() {
    use ParamAxis::{U, V};
    let octant = |scale: f64, small: f64| {
        let ball = sphere_octant();
        let mut n = 0;
        let points = ball.points().map(|&[x, y, z]| {
            n += 1;
            let p = [x * 7.3 * scale, y * 7.3 * scale, (z * 7.3 - 0.9) * scale];
            if n == 9 { [small, p[1], p[2]] } else { p }
        });
        let knots = |a| ball.knot_vector(a).clone();
        NurbsSurface::new(knots(U), knots(V), points, ball.weights().cloned()).unwrap()
    };
    // cut as a restriction cuts, no pole kept
    let ordinary = |s: &NurbsSurface<3>, uv: &Extent2d, direct: bool| {
        let mut piece = s.clone();
        for (axis, lo, hi) in [(U, uv.x_min(), uv.x_max()), (V, uv.y_min(), uv.y_max())] {
            let cut = |s: &NurbsSurface<3>, t: f64| {
                if direct {
                    s.split_direct(axis, t).unwrap()
                } else {
                    s.split_rounded(axis, t).unwrap()
                }
            };
            if lo > 0.0 {
                piece = cut(&piece, lo).1;
            }
            if hi < 1.0 {
                piece = cut(&piece, hi).0;
            }
        }
        piece
    };
    let window = |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    for scale in [1.0, 1_099_511_627_776.0] {
        let mut nets = nets_beside_a_pole(scale).to_vec();
        nets.push(("octant", octant(scale, 0.0)));
        nets.push(("octant, range", octant(scale, 1e-285)));
        for (what, s) in nets {
            for (v, [start, t, end]) in [
                ([0.0, 0.5], [0.0, 0.5, 1.0]),
                ([0.5, 1.0], [0.0, 0.5, 1.0]),
                ([0.2, 0.7], [0.0, 0.3, 1.0]),
                ([0.0, 0.4], [0.0, 0.5, 0.8]),
                ([0.0, 0.4], [0.2, 0.5, 1.0]),
                ([0.0, 1.0], [0.0, 0.5, 0.75]),
                ([0.0, 1.0], [0.5, 0.75, 1.0]),
                ([0.3, 0.6], [0.5, 0.75, 0.9]),
            ] {
                let (a, b) = (window([start, t], v), window([t, end], v));
                let turned = |w: &Extent2d| window([w.y_min(), w.y_max()], [w.x_min(), w.x_max()]);
                let s2 = s.swapped();
                for (how, axis, of, a, b) in [
                    ("as built", U, &s, a, b),
                    ("swapped", V, &s2, turned(&a), turned(&b)),
                ] {
                    for direct in [false, true] {
                        let lines = [(a, true), (b, false)].map(|(uv, last)| {
                            let kept = if direct {
                                of.restrict_direct(&uv)
                            } else {
                                of.restrict(&uv)
                            };
                            let line = end_line(&kept.unwrap(), axis, last);
                            let cut = end_line(&ordinary(of, &uv, direct), axis, last);
                            // the weights and all but the corners as the cuts give them
                            let inner = |l: &[[u64; 4]]| l[1..l.len() - 1].to_vec();
                            let weights =
                                |l: &[[u64; 4]]| l.iter().map(|p| p[3]).collect::<Vec<_>>();
                            let at = (what, scale, how, direct, [start, t, end], v);
                            assert_eq!(inner(&line), inner(&cut), "{at:?}");
                            assert_eq!(weights(&line), weights(&cut), "{at:?}");
                            (line, cut)
                        });
                        let [(l, cut_l), (h, cut_h)] = lines;
                        let same = cut_l == cut_h;
                        assert!(same || start > 0.0, "{what}, {scale}, {how}, {direct}");
                        if same {
                            assert_eq!(
                                l, h,
                                "{what}, {scale}, {how}, {direct}, {start}, {t}, {v:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// Rounded products of one point do not show a point (row `PF7215`): the row `v = 0` of this sheet has the
/// numerators `A` and `fl(1.5 A)` of weights 1 and 1.5, an edge along x of `4e-5` for `A = 0.1 2^42`, and the
/// sheet leaves it along y and z, so its normal at the first corner is z; about one point it would be x.
/// It has no pole, given or cut, and a cut of it is the ordinary one.
#[test]
fn an_edge_of_one_point_s_rounded_products_is_an_edge() {
    use ParamAxis::{U, V};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    for a in [0.1, 0.1 * 4_398_046_511_104.0] {
        let (x, x2) = (a, 1.5 * a);
        assert!(
            !crate::collapse::same_product([x, 1.5], [x2, 1.0]),
            "an edge"
        );
        let h = vec![[x, 0.0, 0.0], [a, 1.0, 0.0], [x2, 0.0, 0.0], [a, 0.0, 1.0]];
        let ws = Net::new(2, 2, vec![1.0, 1.0, 1.5, 1.0]).unwrap();
        let s = NurbsSurface::from_homogeneous(k(), k(), Net::new(2, 2, h).unwrap(), ws).unwrap();
        for s in [s.clone(), s.swapped(), s.reversed(U), s.reversed(V)] {
            assert!(s.pole_factors().is_empty(), "{a}");
            assert_eq!(s.pole_points(), [None; 4]);
            for uv in [
                [0.0, 0.0, 0.5, 1.0],
                [0.25, 0.0, 1.0, 0.5],
                [0.0, 0.0, 1.0, 0.5],
            ] {
                let (x, y) = (s.domain().x_min(), s.domain().y_min());
                let uv = Extent2d::from_bounds(x + uv[0], y + uv[1], x + uv[2], y + uv[3]).unwrap();
                let cut = s.restrict(&uv).unwrap();
                assert_eq!(cut.pole_points(), [None; 4], "{a}, {uv:?}");
                assert_eq!(cut, s.restrict_rounded(&uv).unwrap(), "{a}, {uv:?}");
            }
        }
    }
}

/// The point a side is known to be is the same number after one cut, two and three, whichever way they go,
/// and in a net turned, moved or scaled: every homogeneous point of the side is its rounded
/// product. With a coordinate whose products are not rounded relative to their size (under the normal
/// range, or near the format's largest) nothing is written and nothing known: the cut is the ordinary one. Zero is no such coordinate.
#[test]
fn a_known_pole_is_the_same_point_after_every_cut() {
    use ParamAxis::{U, V};
    let ball = sphere_octant();
    let about = |o: [f64; 3], r: f64| {
        let at = ball.points().map(|p| {
            [0, 1, 2].map(|k| {
                if r * p[k] == 0.0 {
                    o[k]
                } else {
                    o[k] + r * p[k]
                }
            })
        });
        let knots = |a| ball.knot_vector(a).clone();
        NurbsSurface::new(knots(U), knots(V), at, ball.weights().cloned()).unwrap()
    };
    let window = |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    let cuts = [
        window([0.2, 0.9], [0.0, 1.0]),
        window([0.2, 0.7], [0.0, 0.8]),
        window([0.35, 0.6], [0.0, 0.3]),
    ];
    let products = |s: &NurbsSurface<3>, a: [f64; 3]| {
        for ([x, y, z, w], j) in end_line(s, V, false).into_iter().zip(0..) {
            let w = f64::from_bits(w);
            assert_eq!([x, y, z], a.map(|c| (c * w).to_bits()), "{a:?}, {j}");
        }
    };
    for o in [[31.7, -84.3, 12.9], [0.0, 0.0, -7.3], [0.0, 0.1, 40.3]] {
        let mut s = about(o, 7.3);
        let a = *s.points().get(0, 0).unwrap();
        for (n, uv) in cuts.iter().enumerate() {
            s = if n == 1 {
                s.restrict_direct(uv)
            } else {
                s.restrict(uv)
            }
            .unwrap();
            assert_eq!(s.pole_points(), [None, None, Some(a), None], "{o:?}, {n}");
            products(&s, a);
            assert_eq!(s.pole_factors().len(), 1, "{o:?}, {n}");
        }
        assert_eq!(s.swapped().pole_points(), [Some(a), None, None, None]);
        assert_eq!(s.swapped().pole_factors().len(), 1);
        assert_eq!(s.reversed(V).pole_points(), [None, None, None, Some(a)]);
        assert_eq!(s.reversed(V).pole_factors().len(), 1);
        assert_eq!(s.with_weights_scaled(3).unwrap().pole_factors().len(), 1);
        let (moved, _, one) = s.less_with_poles([1.7, 0.3, -9.1]).unwrap();
        assert!(one);
        assert_eq!(moved.pole_factors().len(), 1);
        let shift = Affine::translation(Vec3::new(0.3, -11.1, 5.7));
        assert_eq!(s.transformed(&shift).unwrap().pole_factors().len(), 1);
    }
    for (o, r) in [
        ([1e-285, 0.0, 0.0], 7.3),
        ([0.0, -1e-320, 0.0], 7.3),
        ([0.0, 1e285, 0.0], 7.3),
    ] {
        let s = about(o, r);
        for uv in &cuts {
            let cut = s.restrict(uv).unwrap();
            assert_eq!(cut.pole_points(), [None; 4], "{o:?}");
            assert_eq!(cut, s.restrict_rounded(uv).unwrap(), "{o:?}");
        }
    }
}

/// The side of an older record: a flat net of degrees 1 and 2 whose low u side is `(1, 0, 0)` twice and
/// then the next number up. The first half of a cut along that side rounds the three onto one point.
fn older_side(rational: bool) -> NurbsSurface<3> {
    let points = vec![
        [1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0_f64.next_up(), 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    let k = |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
    let weights = rational.then(|| Net::new(2, 3, vec![1.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap());
    NurbsSurface::new(k(1), k(2), Net::new(2, 3, points).unwrap(), weights).unwrap()
}

/// Row `PF7215`: a side that is one point only by an older record's estimate stays an estimate in every
/// net made from the net it is a side of, whichever side it is and whatever its numbers round to: no
/// cut, edit, move or rebuild gives it a pole's factor. Without the mark the first half of the rounded cut
/// has one, so the numbers alone would.
#[test]
fn an_older_side_is_an_estimate_in_every_net_made_from_it() {
    use crate::{CompatibleSurfaces, SideContinuity};
    let bare = older_side(false)
        .split_rounded(ParamAxis::V, 0.5)
        .unwrap()
        .0;
    assert_eq!(bare.pole_factors().len(), 1, "its numbers are one point");
    let marks = |s: &NurbsSurface<3>| s.side_origins().map(|o| o == SideOrigin::Older);
    for rational in [false, true] {
        let first = older_side(rational).with_older_sides();
        assert_eq!(marks(&first), [true, false, false, false]);
        for (k, side) in Boundary::ALL.into_iter().enumerate() {
            let s = first.unturned(side);
            let what = format!("rational {rational}, {side:?}");
            let whole = [0, 1, 2, 3].map(|j| j == k);
            let is = |made: &NurbsSurface<3>, want: [bool; 4], how: &str| {
                assert_eq!(marks(made), want, "{what}, {how}");
                assert!(made.pole_factors().is_empty(), "{what}, {how}");
            };
            let stays = |made: &NurbsSurface<3>, how: &str| is(made, whole, how);
            stays(&s, "turned");
            for axis in [ParamAxis::U, ParamAxis::V] {
                // the piece at the side's own end keeps it, and both do of a cut along it
                let (low, high) = match (side.along() == axis, side) {
                    (true, _) => (whole, whole),
                    (false, Boundary::UMin | Boundary::VMin) => (whole, [false; 4]),
                    (false, Boundary::UMax | Boundary::VMax) => ([false; 4], whole),
                };
                for at in [0.5, 0.25, 0.8] {
                    let (lo, hi) = s.knot_vector(axis).ends();
                    let at = lo + at * (hi - lo);
                    for (how, (a, b)) in [
                        ("split", s.split(axis, at).unwrap()),
                        ("split_rounded", s.split_rounded(axis, at).unwrap()),
                        ("split_direct", s.split_direct(axis, at).unwrap()),
                    ] {
                        is(&a, low, how);
                        is(&b, high, how);
                        // and cut again
                        let mid = a.knot_vector(axis).ends();
                        let again = a.split_rounded(axis, 0.5 * (mid.0 + mid.1)).unwrap();
                        is(&again.0, low, "cut twice");
                    }
                    let d = s.domain();
                    let part = match axis {
                        ParamAxis::U => Extent2d::from_bounds(d.x_min(), d.y_min(), at, d.y_max()),
                        ParamAxis::V => Extent2d::from_bounds(d.x_min(), d.y_min(), d.x_max(), at),
                    }
                    .unwrap();
                    is(&s.restrict(&part).unwrap(), low, "restrict");
                    is(&s.restrict_direct(&part).unwrap(), low, "restrict_direct");
                    is(&s.restrict_rounded(&part).unwrap(), low, "restrict_rounded");
                    let knotted = s.insert_knot(axis, at, 1).unwrap();
                    stays(&knotted, "insert_knot");
                    let spans = knotted.spans(axis, lo, 0.5 * (lo + at)).unwrap();
                    if let Some(piece) = spans {
                        is(&piece, low, "spans");
                    }
                    let removed = knotted.remove_knot(axis, at, 1, 1e-9).unwrap();
                    stays(&removed.surface, "remove_knot");
                    let (a, b) = s.split_rounded(axis, at).unwrap();
                    stays(&a.joined(&b, axis, 1e-9).unwrap().surface, "joined");
                }
                stays(&s.elevate(axis, 1).unwrap(), "elevate");
                stays(&s.reversed(axis).reversed(axis), "reversed");
                let same =
                    CompatibleSurfaces::from_surfaces(axis, &[s.clone(), knots_more(&s, axis)]);
                for made in same.unwrap().surfaces() {
                    stays(made, "from_surfaces");
                }
            }
            stays(&s.swapped().swapped(), "swapped");
            let d = s.domain();
            // past the end across from the side, and past both along it: the side runs on
            let grown = {
                let [mut a, mut b] = [d.min(), d.max()];
                if side.along() == ParamAxis::U {
                    (a.x, b.x) = (a.x - 0.1, b.x + 0.1);
                } else {
                    (a.y, b.y) = (a.y - 0.1, b.y + 0.1);
                }
                Extent2d::from_bounds(a.x, a.y, b.x, b.y).unwrap()
            };
            stays(&s.extended(grown).unwrap(), "extended");
            stays(
                &s.extended_ruled_bounded(grown).unwrap().0,
                "extended_ruled",
            );
            let ruled = s.extended_over(grown, SideContinuity::Ruled);
            stays(&ruled.unwrap(), "extended_over ruled");
            // the side's own line has no first leg to continue, so only across from it
            let far = {
                let [mut a, mut b] = [d.min(), d.max()];
                match side {
                    Boundary::UMin => b.x += 0.1,
                    Boundary::UMax => a.x -= 0.1,
                    Boundary::VMin => b.y += 0.1,
                    Boundary::VMax => a.y -= 0.1,
                }
                Extent2d::from_bounds(a.x, a.y, b.x, b.y).unwrap()
            };
            let smooth = s.extended_over(far, SideContinuity::G1);
            stays(&smooth.unwrap(), "extended_over g1");
            let wide = Extent2d::from_bounds(
                d.x_min() - 1.0,
                d.y_min() - 1.0,
                d.x_max() + 1.0,
                d.y_max() + 1.0,
            );
            stays(&s.with_ends(wide.unwrap()).unwrap(), "with_ends");
            for by in [[1e3, 0.0, 0.0], [-0.3, 0.7, 1e6]] {
                let shift = Affine::translation(Vec3::new(by[0], by[1], by[2]));
                stays(&s.transformed(&shift).unwrap(), "transformed");
                stays(&s.less(by).unwrap().0, "less");
                stays(&s.less_with_poles(by).unwrap().0, "less_with_poles");
                let moved = s
                    .points()
                    .map(|p| [p[0] + by[0], p[1] + by[1], p[2] + by[2]]);
                stays(&s.with_points(moved).unwrap(), "with_points");
            }
            stays(&s.with_weights_scaled(3).unwrap(), "with_weights_scaled");
            let ends = [ParamAxis::U, ParamAxis::V].map(|a| s.knot_vector(a).clone());
            let fit = crate::rebuild::refit(&s, [&ends[0], &ends[1]], 10_000);
            stays(&fit.unwrap().unwrap(), "refit");
        }
    }
}

/// `s` with a knot more along `axis`.
fn knots_more(s: &NurbsSurface<3>, axis: ParamAxis) -> NurbsSurface<3> {
    let (lo, hi) = s.knot_vector(axis).ends();
    s.insert_knot(axis, lo + 0.375 * (hi - lo), 1).unwrap()
}

/// Row `PF8525`: weights the size of the least normal number make any distance small in the stored
/// products. A net whose low u side is an edge half a millimetre long, its second weight `2w`, and the same
/// net with every weight doubled: neither side is marked, and none is read as a pole though it is said
/// to be an older one. A side of that weight that is one point to a rounding still is.
#[test]
fn a_side_of_tiny_weight_is_no_point_for_its_products() {
    let w = f64::MIN_POSITIVE;
    let net = |t: f64, by: f64, end: f64| {
        let v = KnotVector::new(1, vec![0.0, 0.0, t, t]).unwrap();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [end, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [2.0, 2.0, 1.0],
        ];
        let weights = [1.0, 2.0 * w, 1.0, 1.0].map(|x| x * by).to_vec();
        let (points, weights) = (Net::new(2, 2, points), Net::new(2, 2, weights));
        NurbsSurface::new(u, v, points.unwrap(), Some(weights.unwrap())).unwrap()
    };
    for t in [fmath::powi(2.0, -495), 1.0] {
        for by in [1.0, 2.0] {
            let s = net(t, by, 0.5);
            let marked = s.clone().with_older_sides();
            assert_eq!(
                marked.side_origins(),
                &[SideOrigin::Unstated; 4],
                "{t} {by}"
            );
            assert!(s.smooth_poles().is_empty(), "{t} {by}");
            // the second check, asked whatever the first said
            let [_, b, c, d] = *s.side_origins();
            let told = s.with_side_origins([SideOrigin::Older, b, c, d]);
            assert!(told.smooth_poles().is_empty(), "{t} {by}: told so");
        }
    }
    // a unit weight's side a rounding apart, and the same net with its weights scaled down
    let a = 0.1_f64;
    for scale in [1.0, fmath::powi(2.0, -900)] {
        let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [a, 0.0, 0.0],
            [a, 1.0, 0.0],
            [a.next_up(), 0.0, 0.0],
            [a, 0.0, 1.0],
        ];
        let weights = Net::new(2, 2, [1.0, 1.0, 1.5, 1.0].map(|x| x * scale).to_vec());
        let points = Net::new(2, 2, points).unwrap();
        let s = NurbsSurface::new(k(), k(), points, Some(weights.unwrap())).unwrap();
        let marked = s.with_older_sides();
        assert_eq!(marked.side_origins()[2], SideOrigin::Older, "{scale}");
    }
}

/// A fan of `n` rows about one point whose products with the weights are rounded, flat, or with every
/// other row lifted off the plane, which makes it no smooth pole.
fn long_fan(n: usize, lift: f64) -> NurbsSurface<3> {
    #[allow(clippy::cast_precision_loss)] // a few thousand rows
    let us: Vec<f64> = (0..n).map(|k| k as f64 / (n - 1) as f64).collect();
    let points = us.iter().enumerate().flat_map(|(k, &u)| {
        let z = if k % 2 == 0 { 0.3 } else { 0.3 + lift };
        [
            [0.1, 0.2, 0.3],
            [0.1 + fmath::cos(u), 0.2 + fmath::sin(u), z],
        ]
    });
    let weights = us.iter().flat_map(|&u| [1.0 + 0.1 * u; 2]).collect();
    let knots = [0.0].into_iter().chain(us.iter().copied()).chain([1.0]);
    let u = KnotVector::new(1, knots.collect()).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(n, 2, points.collect()).unwrap();
    NurbsSurface::new(u, v, net, Some(Net::new(n, 2, weights).unwrap())).unwrap()
}

/// The search of a pole's fan compares every two directions leaving it (row `PF9496`, review 1353N): the
/// pairs are paid before the first is compared, for a fan that is no smooth pole too, and one unit
/// short of the whole is none.
#[test]
fn a_long_fan_is_searched_on_the_caller_s_work() {
    let stop = Stop::new();
    for (lift, poles) in [(0.0, 1), (0.5, 0)] {
        let s = long_fan(4096, lift);
        assert!(!s.one_point_exactly(ParamAxis::U, 0.0));
        let mut whole = Budget::unlimited();
        let found = s.pole_factors_within(&mut whole, &stop).unwrap();
        assert_eq!(found, s.pole_factors());
        assert_eq!(found.len(), poles, "{lift}");
        assert!(whole.used() >= 4096 * 4095 / 2 / 64, "{}", whole.used());
        for limit in [0, 1000, whole.used() - 1] {
            let ended = s.pole_factors_within(&mut Budget::new(limit), &stop);
            let ended = ended.unwrap_err();
            assert!(matches!(ended, NurbsSurfaceError::Exhausted(e) if e.limit == limit));
        }
        let all = s.pole_factors_within(&mut Budget::new(whole.used()), &stop);
        assert_eq!(all.unwrap(), found);
    }
}

/// A stop set while the pairs are compared ends the search: a fan of 32,768 rows has half a billion.
#[test]
fn a_stop_ends_the_search_of_a_fan() {
    let s = long_fan(32_768, 0.0);
    let stop = Stop::new();
    let ended = std::thread::scope(|scope| {
        scope.spawn(|| {
            std::thread::sleep(std::time::Duration::from_millis(30));
            stop.set();
        });
        s.pole_factors_within(&mut Budget::unlimited(), &stop)
    });
    assert!(
        matches!(ended, Err(NurbsSurfaceError::Stopped(_))),
        "{ended:?}"
    );
}
