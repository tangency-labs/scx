// Written for solidcorex. Apache-2.0.
//! Truth tests of [`nurbs_health`]: each flagged net is built so the flaw is a fact of the
//! surface, checked here from the surface itself, and each healthy one is shown free of it.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use crate::{Short, Surface, Torus};

use super::{
    CreasePlace, Flaw, NET_TOL, internal_pole_of, line_folds, net_turns_back, nurbs_health,
    sharpest_crease,
};

fn clamped(degree: usize, interior: &[f64]) -> KnotVector {
    let mut k = vec![0.0; degree + 1];
    k.extend_from_slice(interior);
    k.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(degree, k).unwrap()
}

/// The surface over `u` and `v` whose control point `(i, j)` is `f(i, j)`.
fn surface(u: KnotVector, v: KnotVector, f: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let (rows, cols) = (u.point_count(), v.point_count());
    let points = (0..rows)
        .flat_map(|i| (0..cols).map(move |j| (i, j)))
        .map(|(i, j)| f(i, j))
        .collect();
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), None).unwrap()
}

/// A bicubic Bezier patch over `x(i)` along U (row `i`), `y = j` along V, flat.
fn cubic_in_u(x: [f64; 4]) -> NurbsSurface<3> {
    surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        [x[i], y, 0.0]
    })
}

/// `dS/du . (1, 0, 0)` at `(u, 0.5)`.
fn dx_du(s: &NurbsSurface<3>, u: f64) -> f64 {
    ds_du(s, u)[0]
}

/// `dS/du` at `(u, 0.5)`.
fn ds_du(s: &NurbsSurface<3>, u: f64) -> [f64; 3] {
    let j = s.jet::<1>([u, 0.5], [Approach::Above; 2]).unwrap();
    j.get(1, 0).unwrap()
}

#[test]
fn clean_patch_is_healthy() {
    // a bicubic patch with a bump: every control line advances, nothing collapses
    let s = surface(clamped(3, &[]), clamped(3, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        let z = if (1..=2).contains(&i) && (1..=2).contains(&j) {
            0.5
        } else {
            0.0
        };
        [x, y, z]
    });
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    assert_eq!(
        h.basis,
        Basis::Sampled {
            owed: Owed::SurfaceHealth
        }
    );
}

#[test]
fn net_that_folds_is_flagged() {
    // x(u) over controls 0, 2, -1, 1: forward at both ends and backward at u = 1/2, so the
    // flat sheet lies over itself (two u give the same x on every v line)
    let s = cubic_in_u([0.0, 2.0, -1.0, 1.0]);
    assert!(dx_du(&s, 0.0) > 0.0 && dx_du(&s, 0.5) < 0.0 && dx_du(&s, 1.0) > 0.0);
    let x = |u: f64| s.point([u, 0.5], [Approach::Above; 2]).unwrap()[0];
    // x(1/2) = 1/2 lies between x(0) = 0 and x(1) = 1 inside the backward stretch, and so
    // is reached again on the forward stretches: the sheet crosses itself
    assert!(x(0.5) > x(0.0) && x(0.5) < x(1.0));
    assert_eq!(nurbs_health(&s).flaws, vec![Flaw::Folds]);
    assert!(net_turns_back(&s));
}

#[test]
fn zigzag_boundary_line_of_monotone_surface_passes() {
    // linear in v between two cubic boundary lines along u: x = 0, 1, 2, 3 at v = 0 and
    // x = 0, 2, 1.5, 3 at v = 1. The second turns back, but x'(t) = 3 (2 - 5 t + 4.5 t^2)
    // has no real root, so every v line is monotone in u and refinement shows it. Only a
    // boundary line may zigzag: an interior one keeps the rejection (the pin's rule)
    let x1 = [0.0, 2.0, 1.5, 3.0];
    let s = surface(clamped(3, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x0, y) = (i as f64, j as f64);
        [if j == 0 { x0 } else { x1[i] }, y, 0.0]
    });
    for k in 0..=20 {
        let u = f64::from(k) / 20.0;
        for v in [0.0, 0.5, 1.0] {
            let d = s.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
            assert!(d.get(1, 0).unwrap()[0] > 0.0);
        }
    }
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    // The same zigzag on every line: the pin keeps its flag here (an interior line), but
    // every line is the same monotone cubic, so the sheet is flat and regular and the
    // certificate clears it (PF1532).
    let all = cubic_in_u(x1);
    assert!(net_turns_back(&all));
    let h = nurbs_health(&all);
    assert!(h.is_healthy(), "{h:?}");
}

/// A rational unit circle along U (closed), lifted along V by the cubic Bezier `z` of the
/// controls `z`: a sleeve of the cylinder `x^2 + y^2 = 1`.
fn sleeve(z: [f64; 4]) -> NurbsSurface<3> {
    let ring = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let u = clamped(2, &[0.25, 0.25, 0.5, 0.5, 0.75, 0.75]);
    let v = clamped(3, &[]);
    let points = (0..9)
        .flat_map(|i| (0..4).map(move |j| [ring[i][0], ring[i][1], z[j]]))
        .collect();
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let weights = (0..9)
        .flat_map(|i| (0..4).map(move |_| if i % 2 == 1 { half } else { 1.0 }))
        .collect();
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 4, points).unwrap(),
        Some(Net::new(9, 4, weights).unwrap()),
    )
    .unwrap()
}

/// `dz/dv` of the sleeve over `z`, at `v`: `3 ((z1 - z0) (1-v)^2 + 2 (z2 - z1) v (1-v) +
/// (z3 - z2) v^2)`.
fn rise(z: [f64; 4], v: f64) -> f64 {
    3.0 * ((z[1] - z[0]) * (1.0 - v) * (1.0 - v)
        + 2.0 * (z[2] - z[1]) * v * (1.0 - v)
        + (z[3] - z[2]) * v * v)
}

/// PF1532: a closed net whose lines along V turn back (`z` controls 0, 2, 1, 3) over a
/// sleeve that rises everywhere (`dz/dv = 3 (6 v^2 - 6 v + 2) > 0`): the pin flags every
/// closed net that turns back; the certificate proves the sleeve turns back nowhere.
#[test]
fn closed_net_turning_back_over_a_rising_sleeve_passes() {
    let z = [0.0, 2.0, 1.0, 3.0];
    for k in 0..=20 {
        assert!(rise(z, f64::from(k) / 20.0) > 0.0);
    }
    let s = sleeve(z);
    assert!(net_turns_back(&s));
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
}

/// The sleeve over `z` controls 0, 3, -2, 1 rises, falls back and rises again
/// (`dz/dv = 3 (16 v^2 - 16 v + 3)`, zero at v = 1/4 and 3/4, `S_v = 0` there): it folds
/// over itself, so the certificate fails at the fold and the flag stays.
#[test]
fn closed_sleeve_that_folds_over_itself_is_flagged() {
    let z = [0.0, 3.0, -2.0, 1.0];
    assert!(rise(z, 0.0) > 0.0 && rise(z, 0.5) < 0.0 && rise(z, 1.0) > 0.0);
    assert!(rise(z, 0.25).abs() < 1e-12 && rise(z, 0.75).abs() < 1e-12);
    assert_eq!(nurbs_health(&sleeve(z)).flaws, vec![Flaw::Folds]);
}

/// A sheet that turns back across a knot where it is only `C0` (degree 1 along U, `x`
/// controls 0, 2, 1): each patch is flat and regular, but `S_u` reverses across `u = 1/2`,
/// so the sheet doubles back over itself there and the flag stays.
#[test]
fn sheet_turning_back_across_a_c0_knot_is_flagged() {
    let x = [0.0, 2.0, 1.0];
    let s = surface(clamped(1, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        [x[i], y, 0.0]
    });
    let su = |side| {
        s.jet::<1>([0.5, 0.5], [side, Approach::Above])
            .unwrap()
            .get(1, 0)
            .unwrap()[0]
    };
    assert!(su(Approach::Below) > 0.0 && su(Approach::Above) < 0.0);
    assert!(nurbs_health(&s).flaws.contains(&Flaw::Folds));
}

#[test]
fn coincident_points_at_a_knot_are_a_pole() {
    // degree 2 in u with the knot 1/2 doubled: the row through it alone carries the iso
    // line u = 1/2, and its points coincide
    let s = surface(clamped(2, &[0.5, 0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 2 { [2.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    let a = s.point([0.5, 0.0], [Approach::Above; 2]).unwrap();
    let b = s.point([0.5, 1.0], [Approach::Above; 2]).unwrap();
    assert_eq!(a, b);
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::InternalPole {
            axis: ParamAxis::U,
            knot: 0.5
        }]
    );
    // Row PF2871: the exact test alone, as a maker that keeps a surface only without one
    // asks it; a patch with no such row has none.
    assert_eq!(
        internal_pole_of(&s),
        nurbs_health(&s).flaws.first().copied()
    );
    let plain = surface(clamped(2, &[0.5, 0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        [x, y, 0.0]
    });
    assert_eq!(internal_pole_of(&plain), None);
}

#[test]
fn collapsed_interior_row_off_the_surface_is_cleared() {
    // degree 2 in u over one interior knot: row 1 collapses but row 2 does not, so no iso
    // line at the knot is a point. The row is off the surface (its basis function stays
    // below 1), `S_v = (1 - N_1(u)) (0, 1, 0)` vanishes nowhere and x grows with u, so the
    // normal vanishes nowhere: proved regular, the row is not a flaw (PF2123)
    let s = surface(clamped(2, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i == 1 { [1.0, 0.5, 1.0] } else { [x, y, 0.0] }
    });
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
}

#[test]
fn collapsed_interior_row_that_pinches_the_surface_is_flagged() {
    // a quadratic Bezier in u whose middle row is the point (1, 1/2, 1) and whose last row
    // runs back along y: S(1/2, v) = (1, 1/2, 1/2) for every v, so the iso line u = 1/2 is
    // one point and the normal vanishes along it; no interior knot carries it (no pole)
    let s = surface(clamped(2, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        match i {
            0 => [0.0, y, 0.0],
            1 => [1.0, 0.5, 1.0],
            _ => [2.0, 1.0 - y, 0.0],
        }
    });
    let a = s.point([0.5, 0.0], [Approach::Above; 2]).unwrap();
    let b = s.point([0.5, 1.0], [Approach::Above; 2]).unwrap();
    assert_eq!(a, b);
    assert_eq!(a, [1.0, 0.5, 0.5]);
    assert_eq!(
        nurbs_health(&s).flaws,
        vec![Flaw::DegenerateRow {
            axis: ParamAxis::U,
            index: 1
        }]
    );
}

/// A quadratic Bezier in u whose first two rows are points and whose third is not: `S - S(0)`
/// is `2 u (1 - u) T + u^2 Q(v)`, a point at u = 0 only, so the two rows are one pole of the
/// side (PF3286). With a simple knot after the span two rows that are not points act beside it
/// and could cancel, so the row keeps its flag there.
#[test]
fn rows_of_a_higher_order_pole_on_a_side_are_no_pinch() {
    let net = |i: usize, j: usize| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        if i < 2 {
            [x, 0.0, 0.0]
        } else {
            [x, y, 1.0 - y]
        }
    };
    let h = nurbs_health(&surface(clamped(2, &[]), clamped(1, &[]), net));
    assert!(h.is_healthy(), "{h:?}");
    let simple = nurbs_health(&surface(clamped(2, &[0.5]), clamped(1, &[]), net));
    let row = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    assert_eq!(simple.flaws, vec![row]);
}

/// The net of [`rows_of_a_higher_order_pole_on_a_side_are_no_pinch`], flat, its second row two
/// points `d = 2^-22` apart, which the row test takes for one (t2, batch 1222iH). Across the
/// rows `S` runs by `u^2 - 2 d u (1 - u)`, zero at `u = 2 d / (1 + 2 d)`, inside the span: the
/// surface pinches to a point there and turns over, so the row keeps its flag. Either way
/// round, and from either end.
#[test]
fn a_row_of_two_near_points_beside_a_pole_is_a_pinch() {
    let d = 1.0 / 4_194_304.0;
    let at = |i: usize, j: usize| {
        [
            [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
            [[1.0, 0.0, 0.0], [1.0, -d, 0.0]],
            [[2.0, 0.0, 0.0], [2.0, 1.0, 0.0]],
        ][i][j]
    };
    let row = |axis| vec![Flaw::DegenerateRow { axis, index: 1 }];
    let (two, one) = (|| clamped(2, &[]), || clamped(1, &[]));
    for high in [false, true] {
        let i = |i: usize| if high { 2 - i } else { i };
        let along_u = nurbs_health(&surface(two(), one(), |k, j| at(i(k), j)));
        assert_eq!(along_u.flaws, row(ParamAxis::U));
        let along_v = nurbs_health(&surface(one(), two(), |j, k| at(i(k), j)));
        assert_eq!(along_v.flaws, row(ParamAxis::V));
        // two points stored alike are the side's pole
        let pole = |k: usize, j: usize| if k == 1 { at(1, 0) } else { at(k, j) };
        let h = nurbs_health(&surface(two(), one(), |k, j| pole(i(k), j)));
        assert!(h.is_healthy(), "{h:?}");
    }
}

/// Row `PF8076`: a cubic span whose sides leave one point along one tangent, its first two
/// rows points and its other two `a` and `1` wide across the same way: a cusp, `S` as wide at
/// `t` as `3 t^2 (1 - t) a + t^3`, which is 0 at `t = 0` only. That is the side's pole. With `a`
/// the other way round, `a = -1/3`, the width is `t^2 (2 t - 1)`, 0 at `t = 1/2` too: the span
/// pinches there and the flag stays. Either way round and from either end.
#[test]
fn a_cusp_s_two_point_rows_are_its_side_s_pole_and_a_turned_over_span_s_are_not() {
    let (cubic, one) = (|| clamped(3, &[]), || clamped(1, &[]));
    for (a, healthy) in [(1.0 / 3.0, true), (0.01, true), (-1.0 / 3.0, false)] {
        for high in [false, true] {
            let at = |i: usize, j: usize| {
                let i = if high { 3 - i } else { i };
                let width = [0.0, 0.0, a, 1.0][i];
                #[allow(clippy::cast_precision_loss)]
                [i as f64, width * j as f64, 0.0]
            };
            let u = surface(cubic(), one(), at);
            if a < 0.0 {
                let mid = |v: f64| u.point([0.5, v], [Approach::Above; 2]).unwrap();
                assert_eq!(mid(0.0), mid(1.0));
            }
            let v = surface(one(), cubic(), |j, i| at(i, j));
            let index = if high { 2 } else { 1 };
            for (s, axis) in [(u, ParamAxis::U), (v, ParamAxis::V)] {
                let row = Flaw::DegenerateRow { axis, index };
                let flaws = nurbs_health(&s).flaws;
                assert_eq!(flaws.contains(&row), !healthy, "{a} {high}: {flaws:?}");
                assert_eq!(flaws.is_empty(), healthy, "{a} {high}: {flaws:?}");
            }
        }
    }
}

/// A rational section of width `3 u² ((1-u) a + u)` (#700). The middle control's
/// longitudinal offsets cancel at u = 1/2. For a = -1 the whole section there is
/// one point, even though the span also has the two point-sized rows at its end.
#[test]
fn a_rational_section_can_pinch_again_beyond_a_flat_end() {
    let d = 4.0 * f64::EPSILON;
    let strip = |a: f64, offset: [f64; 2]| {
        let [dx, dy] = offset;
        let row = |x: f64, r: f64, sign: f64| {
            [
                [x, 0.0, 0.0],
                [x + sign * dx, r / 2.0 + sign * dy, 0.0],
                [x, r, 0.0],
            ]
        };
        let rows = [
            row(0.0, 0.0, 0.0),
            row(1.0, 0.0, 1.0),
            row(2.0, a, -1.0),
            row(3.0, 3.0, 0.0),
        ];
        NurbsSurface::new(
            clamped(3, &[]),
            clamped(2, &[]),
            Net::new(4, 3, rows.concat()).unwrap(),
            Some(Net::new(4, 3, [1.0, 0.5, 1.0].repeat(4)).unwrap()),
        )
        .unwrap()
    };
    let sound = nurbs_health(&strip(1.0, [d, 0.0]));
    assert!(sound.is_healthy(), "{sound:?}");
    let pinched = strip(-1.0, [d, 0.0]);
    for v in [0.0, 0.5, 1.0] {
        assert_eq!(
            pinched.point([0.5, v], [Approach::Above; 2]).unwrap(),
            [1.5, 0.0, 0.0]
        );
    }
    let flaw = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    assert!(nurbs_health(&pinched).flaws.contains(&flaw));
    // A step across instead of along the edge reverses the section near the side: the
    // middle ordinate starts as -3 d u, the width as 3 u². Within the rounding of the
    // stored points it is no step; past it the row keeps its flag, along the edge too.
    assert!(nurbs_health(&strip(1.0, [0.0, -d])).is_healthy());
    for offset in [[0.0, -1e-12], [0.0, 1e-12], [1e-12, 0.0]] {
        assert!(nurbs_health(&strip(1.0, offset)).flaws.contains(&flaw));
    }
}

/// Row `PF9975`: a net whose iso lines' outer ends part one way while a span between them is one
/// point: at u = 1/2 the whole middle span across, `v` in [1/4, 3/4], is (1/8, 1, h), a millimetre from
/// the pole. A height `h` that has nothing to do with it does not hide the step of `d`.
#[test]
fn a_span_between_the_ends_of_a_flat_ended_net_can_pinch() {
    let strip = |d: f64, h: f64| {
        let rows = [
            [0.0, 0.0, 0.0, 0.0],
            [0.0, 0.0, -d, 0.0],
            [0.0, 0.5, 0.5 + 2.0 * d, 1.0],
        ];
        surface(clamped(2, &[]), clamped(1, &[0.25, 0.75]), |i, j| {
            [rows[i][j], i as f64, h]
        })
    };
    let flaw = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    for h in [0.0, scx_num::fmath::powi(2.0, 30)] {
        for d in [
            scx_num::fmath::powi(2.0, -51),
            scx_num::fmath::powi(2.0, -21),
        ] {
            let s = strip(d, h);
            let at = |v: f64| s.point([0.5, v], [Approach::Above; 2]).unwrap();
            assert_eq!(at(0.25), [0.125, 1.0, h]);
            assert_eq!([at(0.5), at(0.75)], [at(0.25); 2]);
            let flaws = nurbs_health(&s).flaws;
            assert!(flaws.contains(&flaw), "d {d:e} h {h:e}: {flaws:?}");
        }
    }
}

/// Row `PF9975` (t2 1329O): every weight 1.5, the inner point row's points `1.5 + 2 eps` and
/// `1.5 + 3 eps` up, whose stored numerators are one. The last row stands still over the middle span
/// across, so there every iso line is a point: a finding. Where that row goes on over the span the net
/// is sound.
#[test]
fn a_point_row_of_one_numerator_hides_no_still_span() {
    let (a, b) = (1.5 + 2.0 * f64::EPSILON, 1.5 + 3.0 * f64::EPSILON);
    assert!(a < b && (a * 1.5).to_bits() == (b * 1.5).to_bits());
    let flaw = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    for (third, pinched) in [(0.5, true), (0.75, false)] {
        let rows = [
            [[0.0, 0.0]; 4],
            [[0.0, a], [0.0, b], [0.0, a], [0.0, a]],
            [[0.0, 3.0], [0.5, 3.0], [third, 3.0], [1.0, 3.0]],
        ];
        let points = rows.iter().flatten().map(|&[x, y]| [x, y, 0.0]).collect();
        let s = NurbsSurface::new(
            clamped(2, &[]),
            clamped(1, &[0.25, 0.75]),
            Net::new(3, 4, points).unwrap(),
            Some(Net::new(3, 4, vec![1.5; 12]).unwrap()),
        )
        .unwrap();
        let at = |v: f64| s.point([0.5, v], [Approach::Above; 2]).unwrap();
        assert_eq!(at(0.25) == at(0.75), pinched);
        let flaws = nurbs_health(&s).flaws;
        let want: &[Flaw] = if pinched { &[flaw] } else { &[] };
        assert_eq!(flaws, want, "third {third}");
    }
}

/// Row `PF8076` (t2 1278V): a cubic span, every weight 1.5, whose first row's two stored numerators
/// differ by `2^-42` though both divide to `1024.0000000000002`, its second one point and the other
/// two `2^-10` apart. The span's width times 1.5 is `2^-10 t^2 (3 - 2 t) - 2^-42 (1 - t)^3`, below 0 at
/// `t = 0` and above it at 1: some iso line inside is a point, so the row keeps its flag. With the
/// first row's numerators alike too the width is 0 at `t = 0` only, and the two rows are the pole.
/// Along either parameter and from either end.
#[test]
fn numerators_that_divide_alike_and_differ_are_no_pole() {
    let net = |rows: usize, cols: usize, f: &dyn Fn(usize, usize) -> [f64; 3]| {
        let q = (0..rows).flat_map(|i| (0..cols).map(move |j| f(i, j)));
        Net::new(rows, cols, q.collect()).unwrap()
    };
    let e = 1.0 / 1024.0;
    let up = 1536.0 + 2.0 * f64::EPSILON * 1024.0;
    let hair = up - f64::EPSILON * 1024.0;
    assert!(up > hair && hair > 1536.0);
    assert_eq!((up / 1.5).to_bits(), (hair / 1.5).to_bits());
    for (first, healthy) in [([up, hair], false), ([up, up], true)] {
        let rows = [
            first,
            [1536.0; 2],
            [1536.0, 1536.0 + e],
            [1536.0, 1536.0 + e],
        ];
        let width = |t: f64| {
            let s = 1.0 - t;
            let b = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            rows.iter()
                .zip(b)
                .map(|([p, q], b)| b * (q - p))
                .sum::<f64>()
        };
        assert_eq!(width(1e-7) > 0.0, healthy);
        assert!(width(1e-4) > 0.0);
        for high in [false, true] {
            for axis in [ParamAxis::U, ParamAxis::V] {
                let at = |i: usize, j: usize| {
                    #[allow(clippy::cast_precision_loss)]
                    let x = 150.0 * i as f64;
                    [x, rows[if high { 3 - i } else { i }][j], 0.0]
                };
                let (cubic, one) = (clamped(3, &[]), clamped(1, &[]));
                let s = match axis {
                    ParamAxis::U => NurbsSurface::from_homogeneous(
                        cubic,
                        one,
                        net(4, 2, &at),
                        Net::new(4, 2, vec![1.5; 8]).unwrap(),
                    ),
                    ParamAxis::V => NurbsSurface::from_homogeneous(
                        one,
                        cubic,
                        net(2, 4, &|j, i| at(i, j)),
                        Net::new(2, 4, vec![1.5; 8]).unwrap(),
                    ),
                }
                .unwrap();
                let index = if high { 2 } else { 1 };
                let flaws = nurbs_health(&s).flaws;
                let row = Flaw::DegenerateRow { axis, index };
                assert_eq!(flaws.contains(&row), !healthy, "{axis:?} {high}: {flaws:?}");
            }
        }
    }
}

#[test]
fn point_and_curve_are_flagged() {
    let point = surface(clamped(1, &[]), clamped(1, &[]), |_, _| [3.0, 4.0, 5.0]);
    assert_eq!(nurbs_health(&point).flaws, vec![Flaw::Point]);
    // every column the same: S does not move with v
    let curve = surface(clamped(2, &[]), clamped(1, &[]), |i, _| {
        #[allow(clippy::cast_precision_loss)]
        let x = i as f64;
        [x, x * x, 0.0]
    });
    assert_eq!(nurbs_health(&curve).flaws, vec![Flaw::Curve]);
}

/// Row `PF7499`: a curve is told by how wide the surface is, not by how fast its parameters run: a
/// bent patch 20 by 1 is sound on knots from `1e-9` to `1e9` long, and one `1e-7` wide is a curve on
/// each.
#[test]
fn a_curve_is_told_by_its_width_whatever_the_knots() {
    for to in [1e-9, 1e-7, 1e-4, 1.0, 1e4, 1e7, 1e9] {
        let on = |degree: usize| {
            let ends = [0.0, to].map(|k| vec![k; degree + 1]);
            KnotVector::new(degree, ends.concat()).unwrap()
        };
        let strip = |wide: f64| {
            let row = |[x, z]: [f64; 2]| [[x, 0.0, z], [x, wide, z]];
            let points = [[0.0, 0.0], [10.0, 4.0], [20.0, 0.0]].map(row).concat();
            NurbsSurface::new(
                on(2),
                clamped(1, &[]),
                Net::new(3, 2, points).unwrap(),
                None,
            )
            .unwrap()
        };
        let sound = nurbs_health(&strip(1.0));
        assert!(sound.is_healthy(), "{to:e}: {sound:?}");
        assert_eq!(
            nurbs_health(&strip(1e-7)).flaws,
            vec![Flaw::Curve],
            "{to:e}"
        );
    }
}

/// Row `PF7499`: how wide a surface is counts every span, not only those the 13 points of the
/// curve test fall in. Across the short span from an eighth to a quarter of `u`, between them, a
/// flat strip runs 20 mm, evenly or as a smoothstep, or goes round a triangle back to where it
/// began; everywhere else it creeps `5e-7` in all. No curve; and a curve where it runs `2e-7`
/// there, or `4e-7` over a span so short, at the middle point, that its speed there across the
/// whole of `u` would make `2e-3`.
#[test]
fn a_fast_span_between_the_points_read_counts() {
    // x and z at each knot of `s`, over u in [0, 1/8], y from 0 to 1
    let strip = |at: &[(f64, [f64; 2])]| {
        let knots = at.iter().map(|&(s, _)| s / 8.0);
        let ends = [at[0].0 / 8.0, at[at.len() - 1].0 / 8.0];
        let k = std::iter::once(ends[0]).chain(knots).chain([ends[1]]);
        let u = KnotVector::new(1, k.collect()).unwrap();
        surface(u, clamped(1, &[]), |i, j| {
            let (s, [x, z]) = at[i];
            #[allow(clippy::cast_precision_loss)]
            let y = j as f64;
            [x + 5e-7 * s, y, z]
        })
    };
    let ramp = |high: f64, a: f64, b: f64| {
        strip(&[
            (0.0, [0.0, 0.0]),
            (a, [0.0, 0.0]),
            (b, [high, 0.0]),
            (1.0, [high, 0.0]),
        ])
    };
    let even = nurbs_health(&ramp(20.0, 0.125, 0.25));
    assert!(even.is_healthy(), "{even:?}");

    // the same, each piece a cubic, the middle one `20 (3 q^2 - 2 q^3)`
    let breaks = [0.0, 0.125, 0.25, 1.0];
    let mut knots = vec![0.0];
    for b in breaks {
        knots.extend([b / 8.0; 3]);
    }
    knots.push(0.125);
    let smooth = surface(
        KnotVector::new(3, knots).unwrap(),
        clamped(1, &[]),
        |i, j| {
            let (piece, k) = ((i / 3).min(2), i - 3 * (i / 3).min(2));
            #[allow(clippy::cast_precision_loss)]
            let (q, y) = (k as f64 / 3.0, j as f64);
            let s = breaks[piece] + q * (breaks[piece + 1] - breaks[piece]);
            let high = if i > 4 { 20.0 } else { 0.0 };
            [high + 5e-7 * s, y, 0.0]
        },
    );
    let smooth = nurbs_health(&smooth);
    assert!(smooth.is_healthy(), "{smooth:?}");

    let round = nurbs_health(&strip(&[
        (0.0, [0.0, 0.0]),
        (0.125, [0.0, 0.0]),
        (0.16, [10.0, 0.0]),
        (0.21, [5.0, 8.0]),
        (0.25, [0.0, 0.0]),
        (1.0, [0.0, 0.0]),
    ]));
    assert!(!round.flaws.contains(&Flaw::Curve), "{round:?}");

    for thin in [ramp(2e-7, 0.125, 0.25), ramp(4e-7, 0.4999, 0.5001)] {
        assert_eq!(nurbs_health(&thin).flaws, vec![Flaw::Curve]);
    }
}

/// Control points alike along `u` make a curve only where the weights keep their ratios: a middle
/// weight that grows from 1 to 5 sweeps the parabola's inside, one scaled with its row does not.
#[test]
fn a_net_thin_but_for_its_weights_is_no_curve() {
    let flaws = |far: [f64; 3]| {
        let row = [[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, 0.0, 0.0]];
        let weights = [[1.0, 1.0, 1.0], far].concat();
        let s = NurbsSurface::new(
            clamped(1, &[]),
            clamped(2, &[]),
            Net::new(2, 3, [row, row].concat()).unwrap(),
            Some(Net::new(2, 3, weights).unwrap()),
        );
        nurbs_health(&s.unwrap()).flaws
    };
    assert!(!flaws([1.0, 5.0, 1.0]).contains(&Flaw::Curve));
    assert_eq!(flaws([3.0, 3.0, 3.0]), vec![Flaw::Curve]);
}

/// Row `PF7499`: how narrow a curve is does not grow with the distance from the origin. A flat
/// strip `2^-14` mm wide and 1 long, six zones, is sound at `x = 0` and at `x = 2^26`, narrow
/// along `u` or along `v`, across knots `2^-10` or 1 long; one `1e-7` wide is a curve at each.
#[test]
fn a_narrow_strip_is_no_curve_wherever_it_stands() {
    let wide = 1.0 / 16_384.0;
    for x in [0.0, 67_108_864.0] {
        for to in [1.0 / 1_024.0, 1.0] {
            for along_u in [true, false] {
                let strip = |wide: f64| {
                    let short = KnotVector::new(1, vec![0.0, 0.0, to, to]).unwrap();
                    let (u, v) = if along_u {
                        (short, clamped(1, &[]))
                    } else {
                        (clamped(1, &[]), short)
                    };
                    #[allow(clippy::cast_precision_loss)]
                    let s = surface(u, v, |i, j| {
                        let (i, j) = if along_u { (i, j) } else { (j, i) };
                        [x, wide * i as f64, j as f64]
                    });
                    nurbs_health(&s)
                };
                let case = format!("x {x:e}, knots {to:e}, along u {along_u}");
                let sound = strip(wide);
                assert!(sound.is_healthy(), "{case}: {sound:?}");
                assert_eq!(strip(1e-7).flaws, vec![Flaw::Curve], "{case}");
            }
        }
    }
}

/// Row `PF7499`: a rational surface is evaluated from `w P`, which stands a rounding of the
/// coordinates off `P`. The net shows it thin where that rounding is far below the tolerance,
/// and shows nothing where it is above; without weights the points are what is evaluated.
#[test]
fn rounding_counts_against_a_thin_net() {
    let thin = |x: f64, weights: Option<[f64; 4]>| {
        let points = [[x, 0.0, 0.0], [x, 0.0, 1.0], [x, 1e-7, 0.0], [x, 1e-7, 1.0]];
        let s = NurbsSurface::new(
            clamped(1, &[]),
            clamped(1, &[]),
            Net::new(2, 2, points.to_vec()).unwrap(),
            weights.map(|w| Net::new(2, 2, w.to_vec()).unwrap()),
        );
        super::is_thin(&s.unwrap(), ParamAxis::U, NET_TOL)
    };
    let weights = Some([1.0, 3.0, 0.7, 2.1]);
    let far = 17_179_869_184.0;
    assert!(thin(0.0, weights) && thin(67_108_864.0, weights));
    assert!(!thin(far, weights));
    assert!(thin(0.0, None) && thin(far, None));
}

/// The unit normal of `s` at `uv` from the side `side`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2], side: Approach) -> [f64; 3] {
    let j = s.jet::<1>(uv, [side; 2]).unwrap();
    let (a, b) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
    let n = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    [n[0] / l, n[1] / l, n[2] / l]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[test]
fn flat_corner_is_flagged() {
    // a biquadratic sheet whose first control row and column leave the corner along x both:
    // there Su = Sv = (2, 0, 0), parallel and not zero, so the corner has no normal
    let s = surface(clamped(2, &[]), clamped(2, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64 + j as f64, j as f64);
        if (i, j) == (0, 1) {
            [1.0, 0.0, 0.0]
        } else {
            [x, y, 0.0]
        }
    });
    let j = s.jet::<1>([0.0, 0.0], [Approach::Above; 2]).unwrap();
    assert_eq!(j.get(1, 0).unwrap(), [2.0, 0.0, 0.0]);
    assert_eq!(j.get(0, 1).unwrap(), [2.0, 0.0, 0.0]);
    let flaws = nurbs_health(&s).flaws;
    assert_eq!(
        flaws.first(),
        Some(&Flaw::FlatCorner {
            u_max: false,
            v_max: false
        }),
        "{flaws:?}"
    );
}

/// The pin's `face_flat_corners` (ops `check.rs`): the flat corner of the sheet above as its
/// point, the corner (0, 0, 0); a sheet whose four corners all turn has none, and so has a
/// sphere, whose corners are its poles (`Su` vanishes there).
#[test]
fn flat_corners_name_their_points() {
    use crate::{Sphere, Surface, flat_corners};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use std::sync::Arc;
    let flat = surface(clamped(2, &[]), clamped(2, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64 + j as f64, j as f64);
        if (i, j) == (0, 1) {
            [1.0, 0.0, 0.0]
        } else {
            [x, y, 0.0]
        }
    });
    assert_eq!(
        flat_corners(&Surface::Nurbs(Arc::new(flat))),
        vec![Point3::new(0.0, 0.0, 0.0)]
    );
    let square = surface(clamped(1, &[]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (i as f64, j as f64);
        [x, y, 0.0]
    });
    assert!(flat_corners(&Surface::Nurbs(Arc::new(square))).is_empty());
    let ball: Surface = Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    assert!(flat_corners(&ball).is_empty());
}

/// A sheet linear in u over `x` (with heights `z`), one knot doubled at 1/2, and v along y.
fn bent(x: [f64; 3], y: [f64; 3], z: [f64; 3]) -> NurbsSurface<3> {
    surface(clamped(1, &[0.5]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let w = j as f64;
        [x[i], y[i] + w, z[i]]
    })
}

#[test]
fn crease_across_a_knot_is_flagged_and_herringbone_is_not() {
    // a sheet folded up by 45 degrees at u = 1/2: the normals of the two halves differ
    let s = bent([0.0, 1.0, 2.0], [0.0; 3], [0.0, 0.0, 1.0]);
    let (nb, na) = (
        normal(&s, [0.5, 0.5], Approach::Below),
        normal(&s, [0.5, 0.5], Approach::Above),
    );
    assert!(dot(nb, na) < 0.75, "{nb:?} {na:?}");
    assert!(nurbs_health(&s).flaws.contains(&Flaw::Crease {
        axis: ParamAxis::U,
        knot: 0.5
    }));
    // the iso line turns in the plane at u = 1/2, but the sheet is flat: one normal
    let flat = bent([0.0, 1.0, 2.0], [0.0, 0.0, 1.0], [0.0; 3]);
    assert_eq!(
        normal(&flat, [0.5, 0.5], Approach::Below),
        normal(&flat, [0.5, 0.5], Approach::Above)
    );
    let flaws = nurbs_health(&flat).flaws;
    assert!(
        !flaws.iter().any(|f| matches!(f, Flaw::Crease { .. })),
        "{flaws:?}"
    );
    // and a straight sheet whose speed alone changes at the knot is smooth
    let straight = bent([0.0, 1.0, 3.0], [0.0; 3], [0.0; 3]);
    assert!(nurbs_health(&straight).is_healthy());
}

/// The plate of 41 by 41 control points, linear both ways over knots 1/40 apart, the one at
/// `(i, j)` raised by `h`.
fn raised(i: usize, j: usize, h: f64) -> NurbsSurface<3> {
    let inner: Vec<f64> = (1..40).map(|k| f64::from(k) / 40.0).collect();
    surface(clamped(1, &inner), clamped(1, &inner), |a, b| {
        #[allow(clippy::cast_precision_loss)]
        let (x, y) = (a as f64, b as f64);
        [x, y, if (a, b) == (i, j) { h } else { 0.0 }]
    })
}

/// A crease that one point of a large net makes lies between the lines test 4 reads and is found at
/// the point. The slopes on the two sides are 1 and -1 along one direction, 1 (or -1) along the
/// other: normals `(-1, -1, 1)` and `(1, -1, 1)`, of cosine 1/3. Each knot looked through and each
/// place is paid before it is read, so the grant that is just enough gives the same answer and one
/// fewer ends it.
#[test]
fn the_sharpest_crease_is_found_at_the_point_that_makes_it_and_paid_for() {
    let flat = raised(0, 0, 0.0);
    let find = |was: &NurbsSurface<3>, now: &NurbsSurface<3>, grant: u64| {
        let mut budget = Budget::new(grant);
        let found = sharpest_crease(was, now, &mut budget, &Stop::new());
        (found, budget.used())
    };
    for (i, j) in [(7, 9), (20, 31), (39, 1)] {
        let s = raised(i, j, 1.0);
        let (found, used) = find(&flat, &s, u64::MAX);
        let CreasePlace { at, angle, .. } = found.unwrap().unwrap();
        #[allow(clippy::cast_precision_loss)]
        let want = Point3::new(i as f64, j as f64, 1.0);
        assert!(at.distance(want) < 1e-12, "{at:?}");
        assert!(
            (angle - scx_num::vector3d::acos(1.0 / 3.0)).abs() < 1e-12,
            "{angle}"
        );
        // 43 knots along and 43 across, each way, and 39 creases each way read at 41 places
        assert!(used >= 2 * (2 * 43 + 39 * 41), "{used}");
        assert_eq!(find(&flat, &s, used).0.unwrap(), found_again(&s, &flat));
        assert!(matches!(
            find(&flat, &s, used - 1).0,
            Err(Short::Exhausted(_))
        ));
        assert_eq!(find(&s, &s, u64::MAX).0, Ok(None));
        let stop = Stop::new();
        stop.set();
        let halted = sharpest_crease(&flat, &s, &mut Budget::unlimited(), &stop);
        assert_eq!(halted, Err(Short::Stopped));
    }
}

/// A ridge of two equal peaks, one at each end of the plate: the nearer to the origin is named
/// whichever way the plate's directions run. A crease as sharp as an old one, elsewhere on the same
/// knot line, is told.
#[test]
fn the_crease_named_does_not_depend_on_the_directions_or_on_an_old_one_beside_it() {
    let inner: Vec<f64> = (1..10).map(|k| f64::from(k) / 10.0).collect();
    let plate = |peaks: &[(usize, usize)], back: bool| {
        surface(clamped(1, &inner), clamped(1, &inner), |i, j| {
            let (i, j) = if back { (10 - i, 10 - j) } else { (i, j) };
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            [x, y, if peaks.contains(&(i, j)) { 1.0 } else { 0.0 }]
        })
    };
    for back in [false, true] {
        let flat = plate(&[], back);
        let two = plate(&[(5, 2), (5, 8)], back);
        let at = |was| found_again(&two, was).unwrap().at;
        assert!(at(&flat).distance(Point3::new(5.0, 2.0, 1.0)) < 1e-12);
        let one = plate(&[(5, 2)], back);
        assert!(at(&one).distance(Point3::new(5.0, 8.0, 1.0)) < 1e-12);
    }
}

/// A strip 1 wide along y, linear both ways over the inner knots `knots`, its section climbing by
/// `slopes` (radians) over successive runs of 1 along x; run from its other end with `back`.
fn strip(knots: &[f64], slopes: &[f64], back: bool) -> NurbsSurface<3> {
    let mut at = vec![[0.0, 0.0]];
    for (x, a) in (1_u32..).zip(slopes) {
        let z = at.last().unwrap()[1] + scx_num::fmath::tan(*a);
        at.push([f64::from(x), z]);
    }
    let knots = if back {
        at.reverse();
        knots.iter().rev().map(|k| 1.0 - k).collect()
    } else {
        knots.to_vec()
    };
    surface(clamped(1, &knots), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let y = j as f64;
        [at[i][0], y, at[i][1]]
    })
}

/// Two knots 5e-10 of the range apart whose lines lie 1 mm apart on the sheet are two: a crease of 20
/// degrees made on the second beside an old one of 30 on the first is told, with its own angle and
/// place, and an old one of 30 on the second is not told again for the first being flat. Nor are they
/// one where only the edited surface has the second knot: the old surface is smooth there.
#[test]
fn a_crease_is_held_against_the_old_one_on_its_own_knot_alone() {
    let pair = [0.5, 0.5 + 5e-10];
    let [flat, up, steep] = [0.0_f64, 30.0, 50.0].map(f64::to_radians);
    let was = strip(&pair, &[flat, up, up], false);
    let now = strip(&pair, &[flat, up, steep], false);
    for old in [&was, &strip(&pair[..1], &[flat, up], false)] {
        let made = found_again(&now, old).unwrap();
        assert!(
            (made.angle - 20.0_f64.to_radians()).abs() < 1e-9,
            "{made:?}"
        );
        assert!(
            made.at
                .distance(Point3::new(2.0, 0.0, scx_num::fmath::tan(up)))
                < 1e-9
        );
    }
    let second = strip(&pair, &[flat, flat, up], false);
    for s in [&was, &now, &second] {
        assert_eq!(found_again(s, s), None);
    }
}

/// Turns within a rounding of each other, each a little sharper than the last: the place named is the
/// first of those as sharp as the sharpest, whichever way the sheet runs, and never one that is only
/// as sharp as its neighbour.
#[test]
fn of_turns_that_climb_by_less_than_a_rounding_the_same_one_is_named_both_ways() {
    let knots = [0.25, 0.5, 0.75];
    let slopes = [0.0, 0.1, 0.2 + 0.75e-9, 0.3 + 2.25e-9];
    for back in [false, true] {
        let flat = strip(&knots, &[0.0; 4], back);
        let made = found_again(&strip(&knots, &slopes, back), &flat).unwrap();
        assert!((made.at.x - 2.0).abs() < 1e-12, "{back}: {made:?}");
        assert!(made.at.y.abs() < 1e-12, "{back}: {made:?}");
    }
}

/// A turn under one degree is none (test 4 reads none), so 0.9 degrees made 1.1 is told; 5 made 5.9
/// is not, and 5 made 6.1 is.
#[test]
fn an_old_turn_under_one_degree_counts_as_none() {
    let bent = |by: f64| strip(&[0.5], &[0.0, by.to_radians()], false);
    for (old, new, told) in [(0.9, 1.1, true), (5.0, 5.9, false), (5.0, 6.1, true)] {
        let found = found_again(&bent(new), &bent(old));
        assert_eq!(found.is_some(), told, "{old} {new}: {found:?}");
    }
}

/// A ridge 1 high over two rows of patches, the second row climbing by `c` along it: normals
/// `(-1, -c, 1)` and `(1, -c, 1)`, of cosine `c^2 / (2 + c^2)`, so 90 degrees on the level and
/// `acos(1/3)` at `c = 1`. Laid level, the second row is sharper from where it begins, though the
/// first is as sharp there already from its own side.
#[test]
fn a_ridge_made_sharper_beside_one_as_sharp_is_told_from_where_it_begins() {
    let ridge = |c: f64| {
        surface(clamped(1, &[0.5]), clamped(1, &[0.5]), |i, j| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            let z = if i == 1 { 1.0 } else { 0.0 };
            [x, y, z + if j == 2 { c } else { 0.0 }]
        })
    };
    // made to climb, the ridge is no sharper: what is told is the bend across it where the climb
    // begins, between `(-1, 0, 1)` and `(-1, -1, 1)`
    let bend = found_again(&ridge(1.0), &ridge(0.0)).unwrap();
    assert_eq!(bend.axis, ParamAxis::V);
    assert!((bend.angle - scx_num::vector3d::acos(2.0 / 6.0_f64.sqrt())).abs() < 1e-12);
    let made = found_again(&ridge(0.0), &ridge(1.0)).unwrap();
    assert!((made.angle - core::f64::consts::FRAC_PI_2).abs() < 1e-12);
    assert!(
        made.at.distance(Point3::new(1.0, 1.0, 1.0)) < 1e-12,
        "{made:?}"
    );
}

/// The sharpest crease of `now` against `was` on no limit.
fn found_again(now: &NurbsSurface<3>, was: &NurbsSurface<3>) -> Option<CreasePlace> {
    sharpest_crease(was, now, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn nearly_singular_side_is_flagged_and_a_pole_is_not() {
    // the side u = 0 is 1e-6 long: within the approximation tolerance (half the default
    // zone, 5e-6) of a point, yet far from a pole
    let side = |gap: f64| {
        surface(clamped(2, &[]), clamped(2, &[]), move |i, j| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            [x, y * if i == 0 { gap } else { 1.0 }, 0.0]
        })
    };
    let near = side(0.5e-6);
    let a = near.point([0.0, 0.0], [Approach::Above; 2]).unwrap();
    let b = near.point([0.0, 1.0], [Approach::Above; 2]).unwrap();
    assert!((b[1] - a[1] - 1e-6).abs() < 1e-18);
    assert!(nurbs_health(&near).flaws.contains(&Flaw::NearlySingular {
        axis: ParamAxis::U,
        at_max: false
    }));
    let pole = nurbs_health(&side(0.0)).flaws;
    assert!(
        !pole
            .iter()
            .any(|f| matches!(f, Flaw::NearlySingular { .. })),
        "{pole:?}"
    );
}

#[test]
fn open_sides_that_overlap_are_flagged() {
    // a square tube, linear in u around its four walls, whose last wall comes back to the
    // first edge raised by 1/2: u is open (the ends are 1/2 apart) yet the sides u = 0 and
    // u = 1 share z in [1/2, 1] on the line x = y = 0
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let s = surface(clamped(1, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let z = j as f64 + if i == 4 { 0.5 } else { 0.0 };
        [corners[i][0], corners[i][1], z]
    });
    let p0 = s.point([0.0, 1.0], [Approach::Above; 2]).unwrap();
    let p1 = s.point([1.0, 0.5], [Approach::Below; 2]).unwrap();
    assert_eq!(p0, [0.0, 0.0, 1.0]);
    assert_eq!(p1, [0.0, 0.0, 1.0]);
    assert!(
        nurbs_health(&s)
            .flaws
            .contains(&Flaw::SidesOverlap { axis: ParamAxis::U })
    );
    // the same tube closing with no rise is closed, and two sides apart are no overlap
    let shut = surface(clamped(1, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let z = j as f64;
        [corners[i][0], corners[i][1], z]
    });
    let flaws = nurbs_health(&shut).flaws;
    assert!(
        !flaws.iter().any(|f| matches!(f, Flaw::SidesOverlap { .. })),
        "{flaws:?}"
    );
}

/// The square tube of [`open_sides_that_overlap_are_flagged`], its last wall raised by
/// `rise`: the sides `u = 0` and `u = 1` share `z` in `[rise, 1]` on the line `x = y = 0`.
fn raised_tube(rise: f64) -> NurbsSurface<3> {
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    surface(clamped(1, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let z = j as f64 + if i == 4 { rise } else { 0.0 };
        [corners[i][0], corners[i][1], z]
    })
}

/// Row `PT44b` / the pin's `assert_test_surface6` (its coincidence checker's
/// `RangeOfValues` on the two iso boundaries): an overlap of the sides shorter than a
/// sixteenth of a side (the old 17-sample screen needed two neighbouring samples on it) is
/// flagged. At a rise of 0.97 the sides share `z` in `[0.97, 1]`, 0.03 long; at a rise of 1
/// they only touch at one point, and at 1.5 they are apart.
#[test]
fn a_short_overlap_of_open_sides_is_flagged() {
    let s = raised_tube(0.97);
    assert_eq!(
        super::base::sides_overlap(&s),
        Some(Flaw::SidesOverlap { axis: ParamAxis::U })
    );
    assert!(
        nurbs_health(&s)
            .flaws
            .contains(&Flaw::SidesOverlap { axis: ParamAxis::U })
    );
    for rise in [1.0, 1.5] {
        assert_eq!(
            super::base::sides_overlap(&raised_tube(rise)),
            None,
            "rise {rise}"
        );
    }
}

/// Two sides that meet only at both ends (a lens: `u = 0` bows to `x = 1/2`, `u = 1` to
/// `x = -1/2`, both from `(0, 0, 0)` to `(0, 0, 2)`) run together nowhere: the ends are
/// within the tolerance, but the run between them is not, so it is no overlap.
#[test]
fn sides_meeting_only_at_their_ends_do_not_overlap() {
    let s = surface(clamped(1, &[]), clamped(2, &[]), |i, j| {
        let bow = if i == 0 { 1.0 } else { -1.0 };
        match j {
            0 => [0.0, 0.0, 0.0],
            1 => [bow, 0.0, 1.0],
            _ => [0.0, 0.0, 2.0],
        }
    });
    assert_eq!(super::base::sides_overlap(&s), None);
}

/// Row PF2121 / the pin's `assert_test_surface6`: two sides that leave one shared end at
/// no angle and part slowly (`u = 0` the line `y = 0`, `u = 1` the parabola
/// `y = 1e-4 x^2`, in quadratic pieces cut at quarters) lie within the tolerance (twice the
/// default zone, 2e-5) over the first piece, where the gap is at most 6.25e-6, but the
/// sides' own ends give only one drop, the shared end, so the pin's coincidence checker has
/// no range: a face that runs out tangent at a corner, as a chamfer beside a tangent bore
/// does, is no overlap. Their pieces' ends are not the pin's drops. Sides that coincide
/// from such a corner are still flagged.
#[test]
fn sides_parting_slowly_from_a_shared_corner_do_not_overlap_but_coinciding_ones_do() {
    // the control points of x = v (Greville) and of v^2 (t_{j+1} t_{j+2}) on the knots
    // [0, 0, 0, 1/4, 1/2, 3/4, 1, 1, 1]
    let x = [0.0, 0.125, 0.375, 0.625, 0.875, 1.0];
    let square = [0.0, 0.0, 0.125, 0.375, 0.75, 1.0];
    let s = surface(clamped(1, &[]), clamped(2, &[0.25, 0.5, 0.75]), |i, j| {
        let y = if i == 0 { 0.0 } else { 1e-4 * square[j] };
        [x[j], y, 0.0]
    });
    for (v, gap) in [(0.25, 6.25e-6), (1.0, 1e-4)] {
        let a = s.point([0.0, v], [Approach::Below; 2]).unwrap();
        let b = s.point([1.0, v], [Approach::Below; 2]).unwrap();
        assert!((b[1] - a[1] - gap).abs() < 1e-15, "v {v}");
    }
    assert_eq!(super::base::sides_overlap(&s), None);
    // sides that coincide from the shared corner over the first quarter (the same line,
    // `y = 0` for `x` in `[0, 1/4]`) and part only after it: the ends again give one drop,
    // but the sides run together at any radius, so they are flagged (the coordinator's
    // ruling on PF2121, truth over the pin, which flags neither)
    let ys = [0.0, 0.0, 1e-3, 1e-2, 0.1];
    let shared = surface(clamped(1, &[]), clamped(1, &[0.25, 0.5, 0.75]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let x = j as f64 / 4.0;
        [x, if i == 0 { 0.0 } else { ys[j] }, 0.0]
    });
    assert_eq!(
        super::base::sides_overlap(&shared),
        Some(Flaw::SidesOverlap { axis: ParamAxis::U })
    );
    // sides whose own ends bound a run (the raised tube's, sharing z in [0.97, 1]) are
    // still compared piece by piece and flagged
    assert_eq!(
        super::base::sides_overlap(&raised_tube(0.97)),
        Some(Flaw::SidesOverlap { axis: ParamAxis::U })
    );
}

/// Row PF5853 / the pin's `assert_test_surface6`: two sides that meet at both ends and part
/// between them at a small angle, as the two rails of a round between two cylinder walls
/// that touch at both of its vanishing ends (`u = 0` the line `y = 0`, `u = 1` the arc
/// `y = x (1 - x) / 20`, parting at a slope of 1/20 from each end, in quadratic pieces of
/// 1e-4 next to each end). The pin's range is the whole sides, which part, so it flags
/// nothing; each end piece lies wholly within the tolerance (2e-5: its far end 5e-6 off),
/// so piece by piece at the tolerance the sides "overlap" where they only meet. Sides that
/// meet at both ends and coincide over a stretch are still flagged.
#[test]
fn sides_meeting_at_both_ends_and_parting_between_do_not_overlap_but_coinciding_ones_do() {
    use scx_curve::Curve;
    use scx_curve::proximity::Overlap;
    use scx_num::extent1d::Extent1d;
    let knots = [
        0.0,
        0.0,
        0.0,
        1e-4,
        2e-4,
        0.5,
        1.0 - 2e-4,
        1.0 - 1e-4,
        1.0,
        1.0,
        1.0,
    ];
    // a quadratic's control points on these knots are its blossom at `(t_{j+1}, t_{j+2})`:
    // `x = (t1 + t2) / 2`, and `x (1 - x)` gives `(t1 + t2) / 2 - t1 t2`
    let s = surface(clamped(1, &[]), clamped(2, &knots[3..8]), |i, j| {
        let (t1, t2) = (knots[j + 1], knots[j + 2]);
        let x = 0.5 * (t1 + t2);
        let y = if i == 0 { 0.0 } else { (x - t1 * t2) / 20.0 };
        [x, y, 0.0]
    });
    for (v, gap) in [(1e-4, 4.9995e-6), (0.5, 0.0125), (1.0 - 1e-4, 4.9995e-6)] {
        let a = s.point([0.0, v], [Approach::Above; 2]).unwrap();
        let b = s.point([1.0, v], [Approach::Above; 2]).unwrap();
        assert!((b[1] - a[1] - gap).abs() < 1e-15, "v {v}");
    }
    // the end pieces run together at the tolerance (the old piece-by-piece reading)
    let side = |u: f64| Curve::Nurbs(std::sync::Arc::new(s.iso(ParamAxis::U, u).unwrap()));
    let (first, second) = (side(0.0), side(1.0));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for (lo, hi) in [(0.0, 1e-4), (1.0 - 1e-4, 1.0)] {
        let piece = Extent1d::new(lo, hi).unwrap();
        let near = first.proved_overlap(
            &piece,
            &second,
            &piece,
            crate::health::SECTION_TOL,
            &mut budget,
            &stop,
        );
        assert!(matches!(near, Ok(Overlap::Proved(_))), "{lo}: {near:?}");
    }
    assert_eq!(super::base::sides_overlap(&s), None);
    assert!(
        !nurbs_health(&s)
            .flaws
            .iter()
            .any(|f| matches!(f, Flaw::SidesOverlap { .. }))
    );
    // the same on sides that turn a half turn, which the pin cuts in three: two half
    // circles from (1, 0, 0) to (-1, 0, 0), the second turned 1/20 rad about the x axis
    // (the rails of the round on two equal cylinders that touch), knots at 1e-4 and 2e-4
    // from each end
    let tilt = 0.05_f64;
    let (c, sn, w) = (
        scx_num::fmath::cos(tilt),
        scx_num::fmath::sin(tilt),
        core::f64::consts::FRAC_1_SQRT_2,
    );
    let arc = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
    let half = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..2)
        .flat_map(|i| {
            arc.iter().map(move |&[x, y]| {
                if i == 0 {
                    [x, y, 0.0]
                } else {
                    [x, y * c, y * sn]
                }
            })
        })
        .collect();
    let weights = [1.0, w, 1.0, w, 1.0];
    let mut halves = NurbsSurface::new(
        clamped(1, &[]),
        half,
        Net::new(2, 5, points).unwrap(),
        Some(
            Net::new(
                2,
                5,
                weights.iter().chain(weights.iter()).copied().collect(),
            )
            .unwrap(),
        ),
    )
    .unwrap();
    for t in [1e-4, 2e-4, 1.0 - 2e-4, 1.0 - 1e-4] {
        halves = halves.insert_knot(ParamAxis::V, t, 1).unwrap();
    }
    let side = |u: f64| Curve::Nurbs(std::sync::Arc::new(halves.iso(ParamAxis::U, u).unwrap()));
    let (first, second) = (side(0.0), side(1.0));
    for (lo, hi) in [(0.0, 1e-4), (1.0 - 1e-4, 1.0)] {
        let piece = Extent1d::new(lo, hi).unwrap();
        let near = first.proved_overlap(
            &piece,
            &second,
            &piece,
            crate::health::SECTION_TOL,
            &mut budget,
            &stop,
        );
        assert!(matches!(near, Ok(Overlap::Proved(_))), "{lo}: {near:?}");
    }
    assert_eq!(super::base::sides_overlap(&halves), None);
    // sides that meet at both ends and coincide over the first quarter (`y = 0` for `x` in
    // `[0, 1/4]`) before parting are flagged
    let ys = [0.0, 0.0, 1e-2, 1e-2, 0.0];
    let shared = surface(clamped(1, &[]), clamped(1, &[0.25, 0.5, 0.75]), |i, j| {
        #[allow(clippy::cast_precision_loss)]
        let x = j as f64 / 4.0;
        [x, if i == 0 { 0.0 } else { ys[j] }, 0.0]
    });
    assert_eq!(
        super::base::sides_overlap(&shared),
        Some(Flaw::SidesOverlap { axis: ParamAxis::U })
    );
}

/// Row PF5853 round 2 (review 1218zzHQ): sides that turn back on themselves at a quarter and
/// lie a constant `g` apart over `[0.375, 0.625]`. The pin's split test (`is_split_needed`)
/// reads its tangents' polar box about the middle tangent: at `v = 0.25` the sides run back
/// along `-x`, the box is unbounded and the sides are cut in three (at 3/8 and 5/8), so the
/// middle pieces' ends drop onto each other and the run between is checked at the section
/// tolerance (2e-5). The pin (6b3886e7c2, `global_coincidence_checker`) reports that range on
/// both sides for `g` = 0 and 1e-5 and nothing for 3e-5. A turn added over fifth steps never
/// sees the reversal, keeps the sides whole, and their own ends are too far apart to drop.
#[test]
fn sides_turning_back_at_a_quarter_are_cut_in_three_as_the_pin_cuts_them() {
    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    const X: [f64; 13] = [
        0.0, 0.1, 0.2, 0.22, 0.18, 0.16, 0.17, 0.22, 0.26, 0.4, 0.54, 0.7, 0.9,
    ];
    const Y: [f64; 13] = [
        0.0, 0.0, 0.0, 0.02, 0.02, 0.02, 0.04, 0.04, 0.04, 0.04, 0.04, 0.04, 0.04,
    ];
    let net = |g: f64| {
        let z = [
            0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.002, g, g, g, 0.002, 0.01,
        ];
        let v = clamped(
            2,
            &[
                0.205, 0.215, 0.23, 0.27, 0.28, 0.29, 0.35, 0.375, 0.625, 0.65,
            ],
        );
        #[allow(clippy::cast_precision_loss)]
        surface(clamped(1, &[]), v, |i, j| [X[j], Y[j], i as f64 * z[j]])
    };
    for (g, flagged) in [(0.0, true), (1e-5, true), (3e-5, false)] {
        let s = net(g);
        // the gap over the middle third is `g` throughout
        for v in [0.375, 0.5, 0.625] {
            let a = s.point([0.0, v], [Approach::Above; 2]).unwrap();
            let b = s.point([1.0, v], [Approach::Above; 2]).unwrap();
            assert!(((b[2] - a[2]) - g).abs() < 1e-15, "g {g} v {v}");
        }
        let side = Curve::Nurbs(std::sync::Arc::new(s.iso(ParamAxis::U, 0.0).unwrap()));
        let pieces = side
            .coincidence_pieces(Extent1d::new(0.0, 1.0).unwrap(), crate::health::SECTION_TOL)
            .unwrap();
        assert!(
            pieces.iter().any(|p| p.min() == 0.375 && p.max() == 0.625),
            "g {g}: {pieces:?}"
        );
        assert_eq!(
            super::base::sides_overlap(&s),
            flagged.then_some(Flaw::SidesOverlap { axis: ParamAxis::U }),
            "g {g}"
        );
    }
}

/// The pin's #32401 (`small_square_planes_are_checked_for_point_size_in_model_units`): point
/// size is measured in model units, `NET_TOL` = 1e-6 mm. A flat square 0.00005 mm across (the
/// small cap a taper leaves) is no point; one 0.0000005 mm across, all of whose net lies within
/// the tolerance, is.
#[test]
fn small_square_patches_are_checked_for_point_size_in_model_units() {
    let square = |side: f64| {
        surface(clamped(1, &[]), clamped(1, &[]), move |i, j| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64 * side, j as f64 * side);
            [x, y, 0.0]
        })
    };
    let wide = square(0.000_05);
    let corner = |uv| wide.point(uv, [Approach::Above; 2]).unwrap();
    assert!(
        (corner([1.0, 1.0])[0] - 0.000_05).abs() < 1e-18,
        "the square spans its side"
    );
    let flaws = nurbs_health(&wide).flaws;
    assert!(
        !flaws.contains(&Flaw::Point),
        "a square 0.00005 mm across: {flaws:?}"
    );
    assert!(flaws.is_empty(), "a flat square is healthy: {flaws:?}");
    assert_eq!(nurbs_health(&square(0.000_000_5)).flaws, vec![Flaw::Point]);
}

/// Row PF7028: a sheet 2 by 3, bicubic of one span, its inner control point moved by
/// `(-s, 0, h)`. It turns back over itself from `s = 1.5`; its control line does from 2/3, so
/// test 5 asks the proof. At `h = 1e-15`, a refitted flat face's rounding, the normal is nowhere
/// zero and the sheet is folded all the same: flagged. Where it does not turn back, or leans
/// over with room under it (`h = 0.02`), it is not.
#[test]
fn a_fold_flat_to_rounding_keeps_its_flag() {
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let flaws = |s: f64, h: f64| {
        let points = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .map(|(i, j)| {
                let on = if (i, j) == (1, 1) { 1.0 } else { 0.0 };
                [
                    2.0 * f64::from(i) / 3.0 - s * on,
                    f64::from(j),
                    1.0 + h * on,
                ]
            })
            .collect();
        nurbs_health(&NurbsSurface::new(k(), k(), Net::new(4, 4, points).unwrap(), None).unwrap())
            .flaws
    };
    for s in [1.6, 2.0, 3.0] {
        for h in [0.0, 1e-15, 1e-12, 1e-6] {
            assert_eq!(flaws(s, h), vec![Flaw::Folds], "s {s} h {h}");
        }
        assert_eq!(flaws(s, 0.02), vec![], "s {s}");
    }
    // at 1.5 the normal touches zero at a point; at 1.501 the sheet turns back by 1.1e-7
    for s in [1.0, 1.49, 1.5, 1.501] {
        for h in [0.0, 1e-15, 0.02] {
            assert_eq!(flaws(s, h), vec![], "s {s} h {h}");
        }
    }
}

/// A quarter round of radius 6 about the z axis, closed along U: `arcs` cubic arcs a turn, `C1`
/// at double knots, from the rail of radius `rail` (V low) out and down to `rail + 6`. The last
/// row is the first moved by `gap` along the turn.
fn round_on_a_rail(arcs: u32, rail: f64, gap: f64) -> NurbsSurface<3> {
    use scx_num::fmath::{cos, sin};
    let half = core::f64::consts::PI / f64::from(arcs);
    // the arm of a cubic arc of a unit circle over the angle `2 half`
    let arm = 4.0 / 3.0 * sin(0.5 * half) / cos(0.5 * half);
    let mut turn = vec![[1.0, 0.0], [1.0, arm]];
    for k in 1..arcs {
        let a = 2.0 * half * f64::from(k);
        let (c, s) = (cos(a), sin(a));
        turn.push([c + arm * s, s - arm * c]);
        turn.push([c - arm * s, s + arm * c]);
    }
    turn.extend([[1.0, -arm], [1.0, 0.0]]);
    let knots: Vec<f64> = (1..arcs)
        .flat_map(|k| [f64::from(k) / f64::from(arcs); 2])
        .collect();
    let bend = 6.0 * 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    let section = [
        [rail, 0.0],
        [rail + bend, 0.0],
        [rail + 6.0, bend - 6.0],
        [rail + 6.0, -6.0],
    ];
    let last = turn.len() - 1;
    surface(clamped(3, &knots), clamped(3, &[]), |i, j| {
        let ([x, y], [r, z]) = (turn[i], section[j]);
        [r * x, r * y + if i == last { gap } else { 0.0 }, z]
    })
}

/// A round whose net closes to rounding, its last row 5e-12 mm past its first, is healthy: the
/// closing step is no turn of the net.
#[test]
fn a_closed_net_whose_end_rows_differ_by_rounding_is_healthy() {
    for gap in [0.0, 5e-12, -5e-12] {
        let s = round_on_a_rail(16, 2e-4, gap);
        assert_eq!(nurbs_health(&s).flaws, vec![], "gap {gap:e}");
    }
}

/// A wall whose section leaves its seam along `x` and comes back to it along `-x` folds there,
/// whichever way rounding moves its last row off its first.
#[test]
fn a_closed_net_that_doubles_back_at_its_seam_is_flagged() {
    let section = [
        [0.0, 0.0],
        [2.0, 0.0],
        [6.0, -2.0],
        [8.0, 1.0],
        [5.0, 3.0],
        [2.0, 0.0],
        [0.0, 0.0],
    ];
    let g = 5e-12;
    for gap in [[0.0, 0.0], [g, 0.0], [-g, 0.0], [0.0, g], [0.0, -g]] {
        let s = surface(clamped(3, &[0.25, 0.5, 0.75]), clamped(1, &[]), |i, j| {
            let [dx, dy] = if i == 6 { gap } else { [0.0; 2] };
            let z = if j == 0 { 0.0 } else { 4.0 };
            [section[i][0] + dx, section[i][1] + dy, z]
        });
        assert_eq!(nurbs_health(&s).flaws, vec![Flaw::Folds], "gap {gap:?}");
    }
}

/// Whether the extruded wall over `line`, a clamped cubic closed at its ends, reads as folded:
/// the line along U, then along V. The wall is `scale` times as large and moved by `at`.
fn wall_folds(line: &[[f64; 2]], gap: [f64; 2], scale: f64, at: f64) -> [bool; 2] {
    let last = line.len() - 1;
    #[allow(clippy::cast_precision_loss)]
    let interior: Vec<f64> = (1..last - 2)
        .map(|k| k as f64 / (last - 2) as f64)
        .collect();
    let point = |i: usize, j: usize| {
        let ([x, y], [gx, gy]) = (line[i], if i == last { gap } else { [0.0; 2] });
        let z = if j == 0 { 0.0 } else { 4.0 * scale };
        [x * scale + gx + at, y * scale + gy - at, z]
    };
    let (around, up) = (clamped(3, &interior), clamped(1, &[]));
    [
        surface(around.clone(), up.clone(), point),
        surface(up, around, |i, j| point(j, i)),
    ]
    .map(|s| nurbs_health(&s).flaws.contains(&Flaw::Folds))
}

/// A closed line whose last step is some 2e-6 mm long, with a gap of 8e-7 at its seam, answers
/// alike in both orders: that step is a step of the net, at 158 degrees to the first. With the
/// line's last point taken as its first, one order read a turn of 180 degrees and the other none.
#[test]
fn a_short_last_step_beside_the_gap_keeps_its_direction() {
    let line = [
        [0.0, 0.0],
        [2.0, 0.0],
        [6.0, -2.0],
        [8.0, 1.0],
        [5.0, 3.0],
        [2e-6, 0.0],
        [0.0, 8e-7],
    ];
    let reversed: Vec<[f64; 2]> = line.iter().rev().copied().collect();
    assert_eq!(wall_folds(&line, [0.0; 2], 1.0, 0.0), [false; 2]);
    assert_eq!(wall_folds(&reversed, [0.0; 2], 1.0, 0.0), [false; 2]);
}

/// The gap between a closed net's end rows changes no answer, whichever way it points, along U
/// or V, at three sizes and away from the origin: an oval is healthy, and a wall that doubles
/// back on its seam, or one row after or before it, is flagged.
#[test]
fn the_gap_of_a_closed_net_changes_no_answer() {
    let oval = [
        [8.0, 0.0],
        [8.0, 3.0],
        [3.0, 6.0],
        [-5.0, 6.0],
        [-8.0, 0.0],
        [-5.0, -6.0],
        [3.0, -6.0],
        [8.0, -3.0],
        [8.0, 0.0],
    ];
    let mut on_seam = oval;
    on_seam[7] = [8.0, 2.0];
    // the end span runs along x = 8, turns, runs back and turns again: a cusp at each turn
    let run = [[8.0, 0.0], [8.0, 6.0], [8.0, 1.0], [8.0, 4.0]];
    let after = [&run[..], &oval[2..]].concat();
    let before: Vec<[f64; 2]> = after.iter().rev().map(|&[x, y]| [x, -y]).collect();
    for (line, folds) in [
        (&oval[..], false),
        (&on_seam, true),
        (&after, true),
        (&before, true),
    ] {
        for (scale, at) in [(1e-3, 0.0), (1.0, 0.0), (1e3, 0.0), (1.0, 1e3)] {
            for g in [5e-12, 0.9 * NET_TOL] {
                for gap in [[0.0, 0.0], [g, 0.0], [-g, 0.0], [0.0, g], [0.0, -g]] {
                    assert_eq!(
                        wall_folds(line, gap, scale, at),
                        [folds; 2],
                        "{line:?} by {scale:e}, at {at}, gap {gap:?}"
                    );
                }
            }
        }
    }
}

/// The pin's `a_closed_lines_gap_within_its_closure_tolerance_is_not_a_reversal`, but for its
/// corner of 174 degrees, which the pin passes where its gap is square to it.
#[test]
fn a_closing_step_within_the_closure_is_no_step() {
    let folds = |line: &[[f64; 2]]| {
        let line: Vec<Point3> = line.iter().map(|&[x, y]| Point3::new(x, y, 0.0)).collect();
        line_folds(&line, true)
    };
    // a square ring from the middle of a side, travelling up, ending `gap` past its start
    let ring = |gap: f64| {
        [
            [1.0, 0.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, gap],
        ]
    };
    for gap in [1e-11, 1e-9, 0.9 * NET_TOL] {
        assert!(!folds(&ring(gap)), "{gap:e} past the start");
        assert!(!folds(&ring(-gap)), "{gap:e} short of the start");
    }
    assert!(folds(&ring(2.0 * NET_TOL)), "past the closure it is a step");
    let (sin, cos) = scx_num::fmath::sin_cos(3.0_f64.to_radians());
    for gap in [0.0, 1e-9] {
        let back = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [3.0, 0.0], [gap, 0.0]];
        assert!(folds(&back), "{gap:e}: turns back at its seam");
        let corner = [
            [0.0, 0.0],
            [cos, sin],
            [3.0, -1.0],
            [2.0, -2.0],
            [cos, -sin - gap],
            [0.0, -gap],
        ];
        assert!(folds(&corner), "{gap:e}: a corner of 174 degrees");
    }
}

/// A strip of two spans along U, `x` and `z` its control points there, `half` its half widths.
fn run_out(x: [f64; 7], z: [f64; 7], half: [f64; 7]) -> NurbsSurface<3> {
    surface(clamped(3, &[0.5; 3]), clamped(1, &[]), |i, j| {
        [x[i], if j == 0 { -half[i] } else { half[i] }, z[i]]
    })
}

/// Row `PF8632`: a round whose edge line slows down has control points that turn back where it
/// goes on, and it runs out to a point, where no surface has a normal. The first span's speed is
/// `3 (16 (1-t)^2 - 2 t (1-t) + 5 t^2)`, least `3 * 79/23` at `t = 17/23`.
#[test]
fn a_strip_that_slows_down_and_runs_out_to_a_point_does_not_fold() {
    let z = [0.0, 1.6, 1.5, 2.0, 2.5, 8.0, 14.0];
    let x = [0.0, 16.0, 15.0, 20.0, 25.0, 30.0, 35.0];
    let half = [3.0, 3.0, 3.0, 3.0, 2.0, 1.0, 0.0];
    let s = run_out(x, z, half);
    assert!(net_turns_back(&s));
    // the least speed, per unit of the span (half the domain)
    let t = 17.0 / 23.0;
    assert!((0.5 * dx_du(&s, 0.5 * t) - 3.0 * 79.0 / 23.0).abs() < 1e-12);
    assert!((0..=200).all(|k| dx_du(&s, f64::from(k) / 200.0) > 0.0));
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    // the point at the other end, and along V
    let back = |a: [f64; 7]| core::array::from_fn(|i| a[6 - i]);
    assert!(nurbs_health(&run_out(back(x), back(z), back(half))).is_healthy());
    let turned = surface(clamped(1, &[]), clamped(3, &[0.5; 3]), |i, j| {
        [x[j], if i == 0 { -half[j] } else { half[j] }, z[j]]
    });
    assert!(nurbs_health(&turned).is_healthy());
}

/// The same strip where it does turn back is flagged, before the strip at the point, at the line
/// that parts them, and in it.
#[test]
fn a_strip_that_turns_back_before_it_runs_out_to_a_point_is_flagged() {
    let half = [3.0, 3.0, 3.0, 3.0, 2.0, 1.0, 0.0];
    // in the first span, along one line, so the normal vanishes where it turns: its speed at
    // t = 1/2 is 3 (16 - 28 + 10) / 4
    let x = [0.0, 16.0, 2.0, 12.0, 22.0, 30.0, 35.0];
    let z = [0.0, 1.6, 0.2, 1.2, 3.0, 6.0, 10.0];
    let s = run_out(x, z, half);
    assert!(dx_du(&s, 0.25) < 0.0);
    let flaws = nurbs_health(&s).flaws;
    assert!(flaws.contains(&Flaw::Folds), "{flaws:?}");
    // across the line: forward up to x = 20, backward from it
    let x = [0.0, 6.0, 13.0, 20.0, 14.0, 9.0, 5.0];
    let z = [0.0, 0.1, 0.4, 1.0, 1.1, 2.0, 4.0];
    let s = run_out(x, z, [3.0, 3.0, 3.0, 3.0, 3.0, 1.0, 0.0]);
    assert!(net_turns_back(&s));
    assert!(dx_du(&s, 0.49) > 0.0 && dx_du(&s, 0.51) < 0.0);
    let flaws = nurbs_health(&s).flaws;
    assert!(flaws.contains(&Flaw::Folds), "{flaws:?}");
    // in the strip at the point, along one line: its speed at its middle is 6 (10 - 28 + 16) / 4
    let x = [0.0, 6.0, 13.0, 20.0, 30.0, 16.0, 32.0];
    let s = run_out(x, x.map(|x| 0.1 * x), half);
    assert!(dx_du(&s, 0.75) < 0.0);
    let flaws = nurbs_health(&s).flaws;
    assert!(flaws.contains(&Flaw::Folds), "{flaws:?}");
}

/// The last strip off its line has a normal everywhere, and is no fold; with its turns brought to
/// one place it folds, and is flagged. Each is read alike run out to the point and 3 wide all along.
///
/// **Truth.** The strip is `(x(u), (2 v - 1) h(u), z(u))`, `h > 0` short of the point, so its normal
/// is along `(-z', 0, x')` and vanishes only where `x'` and `z'` do together. In the first span the
/// control values of `x` rise, 0, 6, 13, 20, so `x' > 0`. In the second they are 20, 30, 16, 32: `x'` is a
/// multiple of `10 (1-t)^2 - 28 t (1-t) + 16 t^2 = 54 t^2 - 48 t + 10`, zero at `t = 1/3` and `5/9`
/// alone. For `z = 0.1 x + 0.01 x^2`, control value by control value, `z'` is the same multiple of
/// `30.96 t^2 - 27.68 t + 6`, which is 0.21333 and 0.17778 there: no common zero. At the point
/// itself, the zero of `h` divided out, `x'` is a multiple of 16. For `z = 0.1 x` the two vanish
/// together, and with `1e-9 x^2` added (at most 1e-6) the strip is within the zone of that one.
#[test]
fn a_strip_that_bends_round_and_back_is_no_fold_and_one_that_doubles_back_is() {
    let x = [0.0, 6.0, 13.0, 20.0, 30.0, 16.0, 32.0];
    let run_out_or_not = [[3.0, 3.0, 3.0, 3.0, 2.0, 1.0, 0.0], [3.0; 7]];
    for half in run_out_or_not {
        let s = run_out(x, x.map(|x| 0.1 * x + 0.01 * x * x), half);
        assert!(net_turns_back(&s));
        // the second span is u = (1 + t) / 2: a speed there is 6 times the form above
        for (t, dz) in [(1.0 / 3.0, 0.64 / 3.0), (5.0 / 9.0, 1.6 / 9.0)] {
            let [dx, _, z] = ds_du(&s, 0.5 + 0.5 * t);
            assert!(dx.abs() < 1e-12, "{half:?} at {t}: {dx}");
            assert!((z - 6.0 * dz).abs() < 1e-12, "{half:?} at {t}: {z}");
        }
        // it does run back between them
        assert!(dx_du(&s, 0.72) < 0.0);
        let flaws = nurbs_health(&s).flaws;
        assert!(!flaws.contains(&Flaw::Folds), "{half:?}: {flaws:?}");
        for bend in [0.0, 1e-9] {
            let s = run_out(x, x.map(|x| 0.1 * x + bend * x * x), half);
            assert!(dx_du(&s, 0.72) < 0.0);
            let flaws = nurbs_health(&s).flaws;
            assert!(flaws.contains(&Flaw::Folds), "{half:?}, {bend}: {flaws:?}");
        }
    }
}

/// Row `PF8632`: a strip that turns back on its way to the point where none of its control lines
/// does. Along `v = 1/2` it runs through `x` with the control values 20, 25, 24, 15, whose speed
/// `3 (5 - 12 t - 2 t^2)` changes sign inside the strip, and through the same points again; `z`
/// there is `x / 8`, `y` is 0.
#[test]
fn a_strip_that_doubles_back_under_control_lines_that_do_not_is_flagged() {
    let x = [0.0, 16.0, 15.0, 20.0, 25.0, 24.0, 15.0];
    let half = [3.0, 3.0, 3.0, 3.0, 2.0, 1.0, 0.0];
    let at = |i: usize, j: usize| {
        let bent = if i == 5 {
            [3.0, -1.0, -1.0, 3.0][j] / 16.0
        } else {
            0.0
        };
        let y = half[i] * [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0][j];
        [x[i], y, x[i] / 8.0 + bent]
    };
    let (long, short) = (clamped(3, &[0.5; 3]), clamped(3, &[]));
    let s = surface(long.clone(), short.clone(), at);
    let strip = s.split(ParamAxis::U, 0.5).unwrap().1;
    assert!(!net_turns_back(&strip));
    assert!(dx_du(&s, 0.6) > 0.0 && dx_du(&s, 0.9) < 0.0);
    let turned = surface(short, long, |i, j| at(j, i));
    for s in [s, turned] {
        let flaws = nurbs_health(&s).flaws;
        assert!(flaws.contains(&Flaw::Folds), "{flaws:?}");
    }
}

/// Row `PF8632`: a strip that is a point at both ends is asked of both its spans and of the line
/// between them.
#[test]
fn a_strip_with_a_point_at_both_ends_is_asked_of_the_line_between() {
    let half = [0.0, 1.0, 2.0, 3.0, 2.0, 1.0, 0.0];
    // with a control line along the middle, whose steps the widening does not turn
    let run = |x: [f64; 7], z: [f64; 7]| {
        surface(clamped(3, &[0.5; 3]), clamped(2, &[]), |i, j| {
            [x[i], half[i] * [-1.0, 0.0, 1.0][j], z[i]]
        })
    };
    let x = [0.0, 16.0, 15.0, 20.0, 25.0, 30.0, 35.0];
    let z = [0.0, 1.6, 1.5, 2.0, 2.5, 8.0, 14.0];
    let s = run(x, z);
    assert!(net_turns_back(&s));
    let h = nurbs_health(&s);
    assert!(h.is_healthy(), "{h:?}");
    // forward up to x = 20, backward from it, neither span turning back itself
    let x = [0.0, 6.0, 13.0, 20.0, 14.0, 9.0, 5.0];
    let z = [0.0, 0.1, 0.4, 1.0, 1.1, 2.0, 4.0];
    let s = run(x, z);
    assert!(net_turns_back(&s));
    assert!((1..50).all(|k| dx_du(&s, f64::from(k) / 100.0) > 0.0));
    assert!((51..100).all(|k| dx_du(&s, f64::from(k) / 100.0) < 0.0));
    let flaws = nurbs_health(&s).flaws;
    assert!(flaws.contains(&Flaw::Folds), "{flaws:?}");
}

/// A cubic Bezier in u whose first two rows are points and whose last two are not (row `PF8521`,
/// a round of a sharp edge that fades out): the side's pole where the two run the same way, for
/// `S` then runs across by `3 u^2 (1 - u) d_2 + u^3 d_3`. Where they run against each other it
/// does so by 0 at `u = 3 a / (3 a + 1)`, `d_2 = -a d_3`: a pinch, and the row keeps its flag.
#[test]
fn two_rows_beside_a_higher_order_pole_that_run_one_way_are_no_pinch() {
    let of = |a: f64| {
        nurbs_health(&surface(clamped(3, &[]), clamped(1, &[]), |i, j| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            match i {
                0 | 1 => [x, 0.0, 0.0],
                2 => [x, a * y, 0.0],
                _ => [x, y, 0.0],
            }
        }))
    };
    let sound = of(0.5);
    assert!(sound.is_healthy(), "{sound:?}");
    let row = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    assert_eq!(of(-0.5).flaws, vec![row]);
}

/// The image of `turn` turns of a horn torus's tube from its top to its pole, or from its pole
/// to its bottom: the round of radius `r` about a sharp upright.
fn round_about_an_upright(at: Frame, r: f64, turn: [f64; 2], low: bool) -> NurbsSurface<3> {
    let torus = Torus::horn(at, Length::from_mm(r), Sense::Forward).unwrap();
    // the ends a hair past the quarter, as a face's box has them
    let v = if low { [0.5, 0.75] } else { [0.25, 0.5] };
    let over = Extent2d::from_intervals(
        Extent1d::new(turn[0], turn[1]).unwrap(),
        Extent1d::new(v[0] - 9e-16, v[1] + 9e-16).unwrap(),
    );
    let torus = Surface::Torus(torus);
    torus.to_nurbs_about(&over, &over, 1e-6).unwrap()
}

/// Row `PF9678`: a quarter of a horn torus has its middle row on the axis, one point to a rounding.
/// `S` is `r (1 - sin a)` off the axis at `a` past the top, 0 at the pole only: no pinch, however its
/// turn lies on the arcs. The proof ends where the size times the way from the origin passes some
/// 500 mm2, for there the coordinates' rounding reaches past the zone; the flag stays beyond.
#[test]
fn a_round_about_a_sharp_upright_is_no_pinched_row() {
    let turns = [
        [0.375, 0.625],
        [0.0, 0.25],
        [0.3, 0.62],
        [0.1, 0.17],
        [0.05, 0.5],
        // whole turns, whose ends are one point to a rounding only
        [0.0, 1.0],
        [0.13, 1.13],
    ];
    let tilts = [Vec3::Z, Vec3::new(0.2, -0.3, 0.9)];
    let mut wrong = Vec::new();
    for r in [0.1, 1.5, 2.0, 20.0] {
        for place in [0.0, 6.0, if r < 10.0 { 200.0 } else { 10.0 }] {
            for tilt in tilts {
                let at = Point3::new(place, -place, 18.0);
                let frame = Frame::new(at, tilt, Vec3::X).unwrap();
                for turn in turns {
                    // the uneven whole turn's bounds end sooner
                    if turn[1] > 1.0 && place > 6.0 {
                        continue;
                    }
                    for low in [false, true] {
                        let s = round_about_an_upright(frame, r, turn, low);
                        let h = nurbs_health(&s);
                        if !h.is_healthy() {
                            wrong.push(format!(
                                "{r} {place} {tilt:?} {turn:?} {low}: {:?}",
                                h.flaws
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A ring whose tube touches its axis, the tube whole: it leaves the pole and comes back to it, so
/// the rows beside both ends lie on the axis, a point each to a rounding. `S` is `r (1 - cos a)` off
/// the axis, 0 at the ends alone: sound, like its quarters. Each had a `DegenerateRow`.
#[test]
fn the_whole_tube_of_a_ring_that_touches_its_axis_is_no_pinched_row() {
    let mut wrong = Vec::new();
    for r in [0.5, 3.0, 20.0] {
        for place in [0.0, 6.0] {
            for tilt in [Vec3::Z, Vec3::new(0.2, -0.3, 0.9)] {
                let at = Point3::new(place, -place, 2.0 * place);
                let frame = Frame::new(at, tilt, Vec3::X).unwrap();
                for turn in [[0.0, 0.25], [0.3, 0.62], [0.1, 0.17], [0.05, 0.5]] {
                    for sense in [Sense::Forward, Sense::Reversed] {
                        let torus = Torus::horn(frame, Length::from_mm(r), sense).unwrap();
                        let over = Extent2d::from_intervals(
                            Extent1d::new(turn[0], turn[1]).unwrap(),
                            Extent1d::new(0.5 - 9e-16, 1.5 + 9e-16).unwrap(),
                        );
                        let s = Surface::Torus(torus)
                            .to_nurbs_about(&over, &over, 1e-6)
                            .unwrap();
                        let h = nurbs_health(&s);
                        if !h.is_healthy() {
                            wrong.push(format!(
                                "{r} {place} {tilt:?} {turn:?} {sense:?}: {:?}",
                                h.flaws
                            ));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A quarter turn about `z` of the profile through `(height, radius)` points, spans of degree 2, the
/// second row a rounding off the axis.
fn quarter_turn(profile: &[[f64; 2]]) -> NurbsSurface<3> {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (k, &[z, g]) in profile.iter().enumerate() {
        let off = if k == 1 { 1e-15 } else { 0.0 };
        points.extend([[g + off, 0.0, z], [g, g, z], [0.0, g, z]]);
        weights.extend([1.0, h, 1.0]);
    }
    let spans = (profile.len() - 1) / 2;
    let mut knots = vec![0.0; 3];
    for k in 1..spans {
        knots.extend([k as f64; 2]);
    }
    knots.extend([spans as f64; 3]);
    NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(profile.len(), 3, points).unwrap(),
        Some(Net::new(profile.len(), 3, weights).unwrap()),
    )
    .unwrap()
}

/// Where the profile runs out and straight back at the place two of its spans meet, the wall turns
/// over there, though it goes one way in each span: the row beside its pole keeps its flag. With the
/// way on turned by 90 degrees instead it is a corner, and sound but for that.
#[test]
fn a_profile_that_turns_straight_back_between_two_spans_keeps_its_flag() {
    let row = Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    };
    let start = [[0.0, 0.0], [10.0, 0.0], [20.0, 10.0]];
    for (on, flagged) in [
        ([[15.0, 5.0], [12.0, 9.0]], true),
        ([[15.0, 15.0], [12.0, 19.0]], false),
        ([[30.0, 20.0], [32.0, 28.0]], false),
    ] {
        let profile: Vec<[f64; 2]> = start.into_iter().chain(on).collect();
        let flaws = nurbs_health(&quarter_turn(&profile)).flaws;
        assert_eq!(flaws.contains(&row), flagged, "{on:?}: {flaws:?}");
    }
}

/// A wall whose two spans meet in a fold a full unit off the axis: at the middle of the row they
/// share, the second is the first's last half backwards. Its first column alone turns there by less
/// than half a turn, by as little as `d` is small, so the profile taken from that column says nothing
/// of it. It is not proved, whatever `d` is, and a wall that goes on outwards there is.
#[test]
fn a_fold_between_two_spans_is_not_proved_from_the_first_column() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let net = |rows: &[([f64; 3], f64)]| -> Vec<Vec<([f64; 3], f64)>> {
        rows.iter()
            .map(|&([a, b, c], r)| {
                vec![
                    ([r, 0.0, a], 1.0),
                    ([h * r, h * r, h * b], h),
                    ([0.0, r, c], 1.0),
                ]
            })
            .collect()
    };
    let flat = |z: f64| [z; 3];
    for d in [0.0, 1e-5, 3e-5, 1e-4, 2e-4, 5e-4, 1e-3, 1e-2] {
        for d in [d, -d] {
            let rows = net(&[
                (flat(0.0), 0.0),
                (flat(1.0), 0.0),
                (flat(1.0), 1.0),
                ([1.0 + d, 1.0, 1.0 - d], 0.5),
                (flat(0.75), 0.25),
            ]);
            assert!(!super::turned_from_pole(&rows, 2, 2, 2), "{d}");
            let rows = net(&[
                (flat(0.0), 0.0),
                (flat(1.0), 0.0),
                (flat(1.0), 1.0),
                ([1.0 + d, 1.0, 1.0 - d], 1.5),
                (flat(0.75), 1.75),
            ]);
            // farther off the family the second span's own proof has no room left
            if d.abs() <= 1e-4 {
                assert!(super::turned_from_pole(&rows, 2, 2, 2), "out {d}");
            }
        }
    }
}

/// A narrow slice of the same round, `g = 0.0126` across at its top, its middle row's last point `d`
/// back against the way the round runs: the iso lines' ends part by `t^2 g - 2 t (1 - t) d`, so
/// one is a point at `t = 2 d / (g + 2 d)`, some `2 r t` from the pole. That is past the zone here,
/// a pinch, and the row keeps its flag.
#[test]
fn a_round_about_an_upright_whose_middle_row_turns_over_is_a_pinch() {
    let r = 2.0;
    let s = round_about_an_upright(Frame::WORLD, r, [0.0, 0.001], false);
    let (rows, cols) = (s.points().nrows(), s.points().ncols());
    let net = |d: f64| {
        let mut p = s.points().points().to_vec();
        p[(rows - 1) * cols + 1][1] -= d;
        let points = Net::new(rows, cols, p).unwrap();
        let knots = |a| s.knot_vector(a).clone();
        let weights = s.weights().cloned();
        NurbsSurface::new(knots(ParamAxis::U), knots(ParamAxis::V), points, weights).unwrap()
    };
    assert!(nurbs_health(&net(0.0)).is_healthy());
    let g = r * scx_num::fmath::sin(std::f64::consts::TAU * 0.001);
    for d in [9e-7, 1e-7] {
        let s = net(d);
        let t = 2.0 * d / (g + 2.0 * d);
        assert!(2.0 * r * t > 5e-5, "{d}: {t}");
        // the way across at `t` of the tube, measured from the pole
        let across = |t: f64| {
            let at = |u: f64| s.point([u, 0.5 - 0.25 * t], [Approach::Above; 2]).unwrap();
            at(0.001)[1] - at(0.0)[1]
        };
        assert!(across(0.5 * t) < 0.0 && across(2.0 * t) > 0.0, "{d}");
        let row = Flaw::DegenerateRow {
            axis: ParamAxis::V,
            index: 1,
        };
        assert_eq!(nurbs_health(&s).flaws, vec![row], "{d}");
    }
}

/// A horn torus's tube on both sides of its pole, a quarter turn either way: the
/// iso line at the knot between is that point, inside the surface. A pinch at a knot, and flagged.
#[test]
fn a_horn_torus_through_its_pole_is_a_pinch_at_the_knot() {
    for place in [0.0, 6.0, 400.0] {
        let frame = Frame::new(Point3::new(place, -place, 18.0), Vec3::Z, Vec3::X).unwrap();
        let torus = Torus::horn(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
        let over = Extent2d::from_intervals(
            Extent1d::new(0.0, 0.25).unwrap(),
            Extent1d::new(0.25, 0.75).unwrap(),
        );
        let s = Surface::Torus(torus).to_nurbs(&over).unwrap();
        let pole = Flaw::InternalPole {
            axis: ParamAxis::V,
            knot: 0.5,
        };
        assert_eq!(nurbs_health(&s).flaws, vec![pole], "{place}");
    }
}

/// Batch 1318R (t2): two rows that are one point each and a third whose ends weigh `L` and `H / 2`
/// where the others' weigh `L` and `H`. At `u = 1/2` the first end is `(4, 4) / 4` and the last
/// `(3.5, 3.5) / 3.5`: that iso line is the point `(1, 1)`, `sqrt 2` from the side's, a pinch whatever
/// the weights' size. Far apart, the ratios of their ratios overflow or are no numbers.
#[test]
fn a_pinch_is_flagged_whatever_the_size_of_its_weights() {
    let two = |e: i32| scx_num::fmath::powi(2.0, e);
    let points = [
        [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
        [[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        [[2.0, 4.0, 0.0], [3.0, 7.0, 0.0]],
    ];
    for (l, h) in [
        (0, 0),
        (-450, 450),
        (-515, 515),
        (515, -515),
        (515, -565),
        (-1000, 900),
        (900, -1000),
    ] {
        let weights = [[two(l), two(h)], [two(l), two(h)], [two(l), 0.5 * two(h)]];
        for (axis, high) in [
            (ParamAxis::U, false),
            (ParamAxis::U, true),
            (ParamAxis::V, false),
            (ParamAxis::V, true),
        ] {
            let k = |k: usize| if high { 2 - k } else { k };
            let (rows, cols) = match axis {
                ParamAxis::U => (3, 2),
                ParamAxis::V => (2, 3),
            };
            let of = |i: usize, j: usize| match axis {
                ParamAxis::U => (k(i), j),
                ParamAxis::V => (k(j), i),
            };
            let all = || (0..rows).flat_map(|i| (0..cols).map(move |j| (i, j)));
            let p = all().map(|(i, j)| of(i, j)).map(|(k, e)| points[k][e]);
            let w = all().map(|(i, j)| of(i, j)).map(|(k, e)| weights[k][e]);
            let s = NurbsSurface::new(
                clamped(rows - 1, &[]),
                clamped(cols - 1, &[]),
                Net::new(rows, cols, p.collect()).unwrap(),
                Some(Net::new(rows, cols, w.collect()).unwrap()),
            )
            .unwrap();
            let row = Flaw::DegenerateRow { axis, index: 1 };
            let flaws = nurbs_health(&s).flaws;
            assert!(flaws.contains(&row), "{l} {h} {axis:?} {high}: {flaws:?}");
        }
    }
}

/// The surface whose rows from the side on are `rows`, along `axis`, the side at its low or its high
/// end.
fn from_side(rows: &[[[f64; 3]; 2]; 3], axis: ParamAxis, high: bool) -> NurbsSurface<3> {
    let k = |k: usize| if high { 2 - k } else { k };
    match axis {
        ParamAxis::U => surface(clamped(2, &[]), clamped(1, &[]), |i, j| rows[k(i)][j]),
        ParamAxis::V => surface(clamped(1, &[]), clamped(2, &[]), |i, j| rows[k(j)][i]),
    }
}

/// Batch 1320B (t2): the middle row's points `d` apart beside one point, `H` off in `z`.
/// The last row `(2, 0), (2, 1)`: the iso line at `u = 2 d / (1 + 2 d)` is the point `(2 u, 0, H)`. The
/// last row `(2, 2), (3, 3)`: `x = 2 u + v u^2`, `y = 2 u^2 + v (u^2 - 2 d u (1 - u))`, whose Jacobian at
/// `v = 1/2` is above 0 at `u = 1/4` and below at `3/4`, a fold far from the pole. Neither a height, a
/// move in `y` nor one far point makes the middle row one point or the surface sound.
#[test]
fn a_pinch_or_a_fold_beside_a_pole_is_flagged_wherever_it_stands() {
    let d22 = scx_num::fmath::powi(2.0, -22);
    let d40 = scx_num::fmath::powi(2.0, -40);
    let cases = [
        ("near", d22, [[2.0, 0.0], [2.0, 1.0]]),
        ("far last", d22, [[2.0, 0.0], [2.0, 65536.0]]),
        ("fold", d22, [[2.0, 2.0], [3.0, 3.0]]),
        ("fold", d40, [[2.0, 2.0], [3.0, 3.0]]),
    ];
    for (name, d, last) in cases {
        for h in [0.0, 16384.0, 65536.0, 1e6] {
            for (axis, high) in [
                (ParamAxis::U, false),
                (ParamAxis::U, true),
                (ParamAxis::V, false),
                (ParamAxis::V, true),
            ] {
                let row = |p: [[f64; 2]; 2]| p.map(|[x, y]| [x, y, h]);
                let rows = [
                    row([[0.0, 0.0], [0.0, 0.0]]),
                    row([[1.0, 0.0], [1.0, -d]]),
                    row(last),
                ];
                let flaws = nurbs_health(&from_side(&rows, axis, high)).flaws;
                let flagged = flaws.contains(&Flaw::DegenerateRow { axis, index: 1 });
                assert!(flagged, "{name} {d} {h} {axis:?} {high}: {flaws:?}");
            }
        }
    }
}

/// The round about an upright with one of its points moved, a row on the axis or the top row: each
/// move makes a pinch or a fold, shown where it is, or takes a row of the axis apart by far more
/// than a rounding. All keep the flag, near the origin and far from it.
#[test]
fn a_round_about_an_upright_is_flagged_once_it_folds() {
    let r = 2.0;
    let row = Flaw::DegenerateRow {
        axis: ParamAxis::V,
        index: 1,
    };
    for place in [0.0, 100.0, 65536.0] {
        let at = Point3::new(place, -place, place);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let s = round_about_an_upright(frame, r, [0.0, 0.25], false);
        let (rows, cols) = (s.points().nrows(), s.points().ncols());
        assert_eq!((rows, cols), (3, 3));
        // the rows on the axis a rounding apart always, so no equal bits make them the pole
        let near = |x: f64| x + (x.abs() + r) * 2.3e-16;
        let net = |edit: &dyn Fn(&mut Vec<[f64; 3]>)| {
            let mut p = s.points().points().to_vec();
            for k in [1, 2] {
                p[2 * cols + k] = p[k].map(near);
            }
            edit(&mut p);
            let points = Net::new(rows, cols, p).unwrap();
            let knots = |a| s.knot_vector(a).clone();
            let weights = s.weights().cloned();
            NurbsSurface::new(knots(ParamAxis::U), knots(ParamAxis::V), points, weights).unwrap()
        };
        let sound = nurbs_health(&net(&|_| ())).is_healthy();
        assert_eq!(sound, place < 1e4, "{place}");
        // column 0 is the top's circle, 1 the axis's row, 2 the pole's
        let normal = |s: &NurbsSurface<3>, u: f64, t: f64| {
            let p = |u: f64, t: f64| {
                let p = s.point([u, 0.5 - 0.25 * t], [Approach::Above; 2]).unwrap();
                Vec3::new(p[0], p[1], p[2])
            };
            let h = 1e-4;
            (p(u + h, t) - p(u - h, t)).cross(p(u, t + h) - p(u, t - h))
        };
        // the top's last point carried back past its first: the section turns the other way there
        let back = net(&|p| p[2 * cols] = [place + 1.9 * r, -place - 1.5 * r, p[0][2]]);
        let (a, b) = (normal(&back, 0.02, 0.7), normal(&back, 0.23, 0.7));
        assert!(a.dot(b) < 0.0, "{place}");
        // one point of a row on the axis off it
        let one = net(&|p| p[cols + 1][0] += 1e-7 * r);
        let pole = net(&|p| p[cols + 2][1] += 1e-7 * r);
        for (name, s) in [("back", back), ("axis", one), ("pole", pole)] {
            let flaws = nurbs_health(&s).flaws;
            assert!(flaws.contains(&row), "{name} {place}: {flaws:?}");
        }
    }
}

/// The same round over whole quarters of a turn, a unit large: four of them are one turn and sound, five
/// lie on themselves for a quarter.
#[test]
fn a_round_about_an_upright_of_more_than_a_turn_is_flagged() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
    ];
    for (quarters, sound) in [(1, true), (4, true), (5, false)] {
        let cols = 2 * quarters + 1;
        let weigh = |k: usize| if k % 2 == 1 { h } else { 1.0 };
        let (mut p, mut w) = (Vec::new(), Vec::new());
        for i in 0..3 {
            for j in 0..cols {
                let [x, y] = ring[j % 8];
                // a rounding apart, so no equal bits make the rows the pole
                let e = if j % 2 == 1 { 1e-16 } else { 0.0 };
                p.push(match i {
                    0 => [e, 0.0, 0.0],
                    1 => [e, 0.0, 1.0],
                    _ => [x, y, 1.0],
                });
                w.push(weigh(i) * weigh(j));
            }
        }
        let inner: Vec<f64> = (1..quarters)
            .flat_map(|k| [k as f64 / quarters as f64; 2])
            .collect();
        let s = NurbsSurface::new(
            clamped(2, &[]),
            clamped(2, &inner),
            Net::new(3, cols, p).unwrap(),
            Some(Net::new(3, cols, w).unwrap()),
        )
        .unwrap();
        let row = Flaw::DegenerateRow {
            axis: ParamAxis::U,
            index: 1,
        };
        let flaws = nurbs_health(&s).flaws;
        assert_eq!(!flaws.contains(&row), sound, "{quarters}: {flaws:?}");
    }
}

/// A surface turned about the line `x = y = h` from its pole `(h, h, h)`: the points of `section` a unit
/// above the second row, clamped spans of degree `q` across. The second row's points are a
/// rounding apart in height, so no equal bits make the rows the pole.
fn turned_through(section: &[[f64; 2]], q: usize) -> NurbsSurface<3> {
    raised_through(section, q, |j| j % 2)
}

/// [`turned_through`], the second row's point `j` raised by `up(j)` roundings.
fn raised_through(section: &[[f64; 2]], q: usize, up: impl Fn(usize) -> usize) -> NurbsSurface<3> {
    let h = 0.75;
    let spans = (section.len() - 1) / q;
    let inner: Vec<f64> = (1..spans)
        .flat_map(|k| vec![k as f64 / spans as f64; q])
        .collect();
    surface(clamped(2, &[]), clamped(q, &inner), |i, j| match i {
        0 => [h; 3],
        1 => [h, h, 1.75 + up(j) as f64 * f64::EPSILON],
        _ => [h + section[j][0], h + section[j][1], 2.75],
    })
}

fn quarter_turns([x, y]: [f64; 2], k: usize) -> [f64; 2] {
    [[x, y], [-y, x], [-x, -y], [y, -x]][k % 4]
}

/// Whether the flags of [`turned_through`] name its second row.
fn row_flagged(s: &NurbsSurface<3>) -> bool {
    nurbs_health(s).flaws.contains(&Flaw::DegenerateRow {
        axis: ParamAxis::U,
        index: 1,
    })
}

/// Batch 1322B (t2): a section of five quarters, of degree 6, each quarter's middle net point on the
/// axis but the second's. The angles from net point to net point add up to four quarters,
/// for a point on the axis has none; the fifth quarter lies on the first. Beside it the same
/// quarters with no point on the axis: one to four are sound, five are not.
#[test]
fn a_section_that_repeats_a_quarter_through_net_points_on_the_axis_is_flagged() {
    let quarter = |middle: [f64; 2]| {
        [
            [1.0, 0.0],
            [1.0, 0.25],
            [1.0, 0.5],
            middle,
            [0.5, 1.0],
            [0.25, 1.0],
        ]
    };
    let (on, off) = ([0.0, 0.0], [0.75, 0.75]);
    for start in 0..4 {
        let of = |quarters: usize, middle: &dyn Fn(usize) -> [f64; 2]| {
            let points: Vec<_> = (0..=6 * quarters)
                .map(|j| quarter_turns(quarter(middle(j / 6))[j % 6], j / 6 + start))
                .collect();
            turned_through(&points, 6)
        };
        let s = of(5, &|k| if k == 1 { off } else { on });
        let at = |v: f64| s.point([0.75, v], [Approach::Above; 2]).unwrap();
        let ([a, b, c], [d, e, f]) = (at(0.1), at(0.9));
        assert!((a - d).abs().max((b - e).abs()).max((c - f).abs()) < 1e-14);
        assert!(row_flagged(&s), "{start}");
        for quarters in 1..=5 {
            let s = of(quarters, &|_| off);
            assert_eq!(row_flagged(&s), quarters == 5, "{start} {quarters}");
        }
    }
}

/// Batch 1340N (t2): the same quarters with no point on the axis, the second row a rounding apart
/// inside the spans alone, their ends equal as stored, and at the ends too. Each span parts its
/// ends (PF9975), but the fifth quarter lies on the first: one to four are clean, five are not.
/// Five clear where the row's points are equal as stored, as on main before: row `PF9888`.
#[test]
fn five_quarters_are_flagged_wherever_the_rounding_stands() {
    let quarter = [
        [1.0, 0.0],
        [1.0, 0.25],
        [1.0, 0.5],
        [0.75, 0.75],
        [0.5, 1.0],
        [0.25, 1.0],
    ];
    for quarters in 1..=5 {
        let points: Vec<_> = (0..=6 * quarters)
            .map(|j| quarter_turns(quarter[j % 6], j / 6))
            .collect();
        let inside = raised_through(&points, 6, |j| j % 2);
        let at_ends = raised_through(&points, 6, |j| j.div_ceil(6) % 2);
        for (how, s) in [("inside", inside), ("at the ends", at_ends)] {
            assert_eq!(row_flagged(&s), quarters == 5, "{how} {quarters}");
        }
        assert!(
            !row_flagged(&raised_through(&points, 6, |_| 0)),
            "{quarters}"
        );
    }
}

/// Two exact point rows and two rows left, eight quarters round: every line across ends where it
/// began, so no rule before span-by-span proofs let it by, and it stays flagged.
#[test]
fn a_section_twice_round_is_flagged_beside_exact_point_rows() {
    let points: Vec<_> = (0..=16)
        .map(|j| quarter_turns([[1.0, 0.0], [1.0, 1.0]][j % 2], j / 2))
        .collect();
    let inner: Vec<f64> = (1..8).flat_map(|k| [f64::from(k) / 8.0; 2]).collect();
    let s = surface(clamped(3, &[]), clamped(2, &inner), |i, j| {
        let g = [0.0, 0.0, 1.0, 2.0][i];
        [g * points[j][0], g * points[j][1], i as f64]
    });
    assert!(row_flagged(&s));
}

/// A section of straight pieces from corner to corner of a regular polygon: a whole turn closes on its
/// first corner and no sooner. One piece more, or the last corner `1e-9` past the first, lies on
/// the first piece; `1e-9` short of it does not.
#[test]
fn a_section_is_sound_up_to_the_turn_that_closes_it() {
    for sides in [3, 4, 5, 8, 12] {
        for start in [0.0, 0.1, 0.37] {
            let corner = |k: usize| {
                let turn = start + (k % sides) as f64 / sides as f64;
                let (y, x) = scx_num::fmath::sin_cos(std::f64::consts::TAU * turn);
                [x, y]
            };
            let ring = |pieces: usize| (0..=pieces).map(corner).collect::<Vec<_>>();
            for pieces in 1..=2 * sides {
                let flagged = row_flagged(&turned_through(&ring(pieces), 1));
                assert_eq!(flagged, pieces > sides, "{sides} {start} {pieces}");
            }
            for (past, sound) in [(1e-9, false), (-1e-9, true)] {
                let mut points = ring(sides);
                let [x, y] = points[0];
                points[sides] = [x - past * y, y + past * x];
                let flagged = row_flagged(&turned_through(&points, 1));
                assert_eq!(!flagged, sound, "{sides} {start} {past}");
            }
        }
    }
}
