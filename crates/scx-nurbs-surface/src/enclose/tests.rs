// Written for solidcorex. Apache-2.0.
//! The enclosures against the exact partials of `scx-testkit`, at points of each box.

use super::*;
use crate::Net;
use scx_num::error::ErrorKind;
use scx_testkit::data::SurfaceData;
use scx_testkit::nurbs as tk;
use scx_testkit::rat::Rat;

fn build(d: &SurfaceData<3>) -> NurbsSurface<3> {
    let (p, q) = d.degrees;
    let u = KnotVector::new(p, d.knots_u.clone()).unwrap();
    let v = KnotVector::new(q, d.knots_v.clone()).unwrap();
    let cols = d.knots_v.len() - q - 1;
    let rows = d.points.len() / cols;
    let net = Net::new(rows, cols, d.points.clone()).unwrap();
    let w = d
        .weights
        .as_ref()
        .map(|w| Net::new(rows, cols, w.clone()).unwrap());
    NurbsSurface::new(u, v, net, w).unwrap()
}

/// The exact surface `s` holds: a rational one's stored `w P`, each rounded once from the point
/// and weight it was built of, which is what every evaluation reads. An enclosure about a point
/// by a far piece is narrower than that rounding (row `PF8543`).
fn stored(s: &NurbsSurface<3>) -> tk::Surface<3> {
    let degrees = (s.degree(ParamAxis::U), s.degree(ParamAxis::V));
    let (u, v) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
    match (s.weighted_points(), s.weights()) {
        (Some(h), Some(w)) => {
            tk::Surface::from_homogeneous(degrees, u, v, h.points(), w.points()).unwrap()
        }
        _ => tk::Surface::new(degrees, u, v, s.points().points(), None).unwrap(),
    }
}

/// A biquadratic-by-cubic patch with an interior knot each way (`eval`'s), moved far from
/// the origin when `far`.
fn data(rational: bool, far: bool) -> SurfaceData<3> {
    let knots_u = vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0];
    let knots_v = vec![0.0, 0.0, 0.0, 0.0, 0.25, 1.0, 1.0, 1.0, 1.0];
    let (rows, cols) = (4, 5);
    let shift = if far { 1000.0 } else { 0.0 };
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for i in 0..rows {
        for j in 0..cols {
            let (x, y) = (f64::from(i), f64::from(j));
            points.push([
                x + shift,
                y - shift,
                0.25 * x * y - 0.5 * y + f64::from((i + j) % 3),
            ]);
            weights.push(1.0 + 0.5 * f64::from((i * 3 + j) % 4));
        }
    }
    SurfaceData {
        degrees: (2, 3),
        knots_u,
        knots_v,
        points,
        weights: rational.then_some(weights),
    }
}

/// A Bezier patch of degree `(p, 1)` (`p` past 18 scales by an inexact factorial).
fn bezier(p: usize, rational: bool) -> SurfaceData<3> {
    let knots_u = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let knots_v = vec![0.0, 0.0, 1.0, 1.0];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for i in 0..=p {
        for j in 0..2 {
            let (x, y) = (i as f64, j as f64);
            points.push([x * 0.1, y + 0.01 * x * x, ((i * 7 + j * 3) % 5) as f64]);
            weights.push(1.0 + 0.25 * f64::from(((i + j) % 3) as u32));
        }
    }
    SurfaceData {
        degrees: (p, 1),
        knots_u,
        knots_v,
        points,
        weights: rational.then_some(weights),
    }
}

fn holds(i: Ivl, x: &Rat) -> bool {
    let lo = Rat::from_f64(i.lo).is_none_or(|lo| lo <= *x);
    let hi = Rat::from_f64(i.hi).is_none_or(|hi| *x <= hi);
    lo && hi && !(i.lo.is_nan() || i.hi.is_nan())
}

/// Points of `[lo, hi]`: the ends, the middle and two between.
fn samples(t: Ivl) -> Vec<f64> {
    let mut s = vec![t.lo, t.hi];
    for f in [0.5, 0.125, 0.875] {
        s.push(t.lo + f * (t.hi - t.lo));
    }
    s.retain(|x| t.lo <= *x && *x <= t.hi);
    s.dedup();
    s
}

/// The sides at which the enclosure over `t` must hold the partials at `x`: its own side at
/// an end of a range of nonzero width, both elsewhere.
fn sides(t: Ivl, x: f64) -> Vec<tk::Side> {
    if t.lo < t.hi && x == t.lo {
        vec![tk::Side::Above]
    } else if t.lo < t.hi && x == t.hi {
        vec![tk::Side::Below]
    } else {
        vec![tk::Side::Below, tk::Side::Above]
    }
}

/// Every partial of `jet` holds the exact partial at every sample of the box, less `o`.
fn check_holds<const N: usize>(
    t: &tk::Surface<3>,
    jet: &SurfaceJet<[Ivl; 3], N>,
    [u, v]: [Ivl; 2],
    o: [f64; 3],
) {
    for x in samples(u) {
        for y in samples(v) {
            for su in sides(u, x) {
                for sv in sides(v, y) {
                    let want = t.derivs((x, y), (su, sv), N).unwrap();
                    for a in 0..=N {
                        for b in 0..=N - a {
                            let w = &want.get(a, b).unwrap().exact;
                            let g = jet.get(a, b).unwrap();
                            for e in 0..3 {
                                let we = if (a, b) == (0, 0) {
                                    &w[e] - &Rat::from_f64(o[e]).unwrap()
                                } else {
                                    w[e].clone()
                                };
                                assert!(
                                    holds(g[e], &we),
                                    "({x}, {y}) {su:?} {sv:?} ({a},{b})[{e}]: {:?} {}",
                                    g[e],
                                    we.to_f64()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Boxes narrow and wide, inside a span, across knots, at knots and at the ends.
fn boxes() -> Vec<[Ivl; 2]> {
    let r = |a: f64, b: f64| Ivl::new(a, b);
    vec![
        [r(0.1, 0.2), r(0.3, 0.4)],
        [r(0.3, 0.3), r(0.6, 0.6)],
        [r(0.5, 0.5), r(0.25, 0.25)],
        [r(0.0, 0.0), r(1.0, 1.0)],
        [r(0.45, 0.55), r(0.2, 0.3)],
        [r(0.0, 1.0), r(0.0, 1.0)],
        [r(0.5, 0.75), r(0.25, 0.5)],
        [r(0.25, 0.5), r(0.0, 0.25)],
        [r(0.4999, 0.5001), r(0.9, 1.0)],
        [r(0.3, 0.3000001), r(0.7, 0.7)],
    ]
}

#[test]
fn over_holds_the_exact_partials() {
    for rational in [false, true] {
        for far in [false, true] {
            let d = data(rational, far);
            let s = build(&d);
            let t = stored(&s);
            let o = s.point([0.3, 0.4], [Approach::Above; 2]).unwrap();
            for uv in boxes() {
                for about in [About::Origin, About::Point(o), About::Middle] {
                    let off = if let About::Point(o) = about {
                        o
                    } else {
                        [0.0; 3]
                    };
                    let Ok(j) = s.partials_over::<3>(uv, 0, about) else {
                        // the widest box may not prove the weights positive
                        assert!(rational && uv[0].hi - uv[0].lo == 1.0, "{uv:?}");
                        continue;
                    };
                    check_holds(&t, &j, uv, off);
                    let j0 = s.partials_over::<0>(uv, 0, about).unwrap();
                    assert_eq!(j0.point(), j.point(), "the order does not change a partial");
                }
            }
        }
    }
}

#[test]
fn a_point_box_is_tight() {
    for rational in [false, true] {
        let s = build(&data(rational, false));
        for uv in [[0.3, 0.6], [0.7, 0.1]] {
            let at = uv.map(Ivl::from);
            let jet = s.jet::<2>(uv, [Approach::Above; 2]).unwrap();
            let enc = s.partials_over::<2>(at, 0, About::Origin).unwrap();
            let scale = jet
                .iter()
                .flat_map(|(_, w)| w)
                .fold(1.0_f64, |m, x| m.max(x.abs()));
            for ((ab, g), (_, w)) in enc.iter().zip(jet.iter()) {
                for (g, w) in g.iter().zip(w) {
                    assert!(g.lo <= w && w <= g.hi, "{ab:?}");
                    assert!(g.hi - g.lo <= 1e-11 * scale, "{ab:?} {g:?} {scale}");
                }
            }
        }
    }
}

/// The middle and a point near the box narrow a far surface's rational enclosure.
#[test]
fn about_a_near_point_is_narrower_far_away() {
    let s = build(&data(true, true));
    let uv = [Ivl::new(0.1, 0.2), Ivl::new(0.3, 0.4)];
    let width = |a: About<3>| {
        let j = s.partials_over::<2>(uv, 0, a).unwrap();
        let d = j.get(1, 0).unwrap();
        d.iter().map(|x| x.hi - x.lo).fold(0.0, f64::max)
    };
    let o = s.point([0.15, 0.35], [Approach::Above; 2]).unwrap();
    assert!(width(About::Point(o)) < 0.1 * width(About::Origin));
    assert!(width(About::Middle) < 0.1 * width(About::Origin));
}

/// A rational net far from the origin, enclosed about a point of it, is as narrow as the size of
/// the net allows, not as its coordinates round (row `PF8543`).
#[test]
fn about_a_near_point_a_far_net_is_as_narrow_as_at_home() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], w), ([0.0, 1.0], 1.0)];
    let knots = |k: &[f64], p| KnotVector::new(p, k.to_vec()).unwrap();
    let c = [630_000.3, -220_500.7, 693_000.1];
    let points = arc
        .iter()
        .flat_map(|&([x, y], _)| [0.0, 3.0].map(|z| [c[0] + x, c[1] + y, c[2] + z]))
        .collect();
    let weights = arc.iter().flat_map(|&(_, w)| [w; 2]).collect();
    let s = NurbsSurface::<3>::new(
        knots(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
        knots(&[0.0, 0.0, 1.0, 1.0], 1),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap();
    let o = s.point([0.3, 0.4], [Approach::Above; 2]).unwrap();
    let at = [0.3, 0.4].map(Ivl::from);
    let wide = |about| {
        let j = s.partials_over::<1>(at, 0, about).unwrap();
        j.iter()
            .flat_map(|(_, x)| x.iter().map(|x| x.hi - x.lo).collect::<Vec<_>>())
            .fold(0.0, f64::max)
    };
    assert!(wide(About::Point(o)) < 1e-13, "{:e}", wide(About::Point(o)));
    assert!(wide(About::Origin) > 1e-10);
}

/// The count of roundings the far limit rests on ([`NurbsSurface::roundings`], row `PF8543`) is
/// the half width an enclosure about a point of the surface has, in units of `2^-52` of the
/// coordinates: no less by a fifth, and no more by the half an ulp each operation may add.
#[test]
fn the_roundings_counted_are_the_width_of_the_sums() {
    // just past a power of two, where an ulp is the largest part of a number
    let size = 1100.0;
    for (p, q) in [
        (1, 1),
        (2, 1),
        (2, 2),
        (3, 3),
        (5, 5),
        (7, 7),
        (9, 2),
        (12, 12),
    ] {
        let knots =
            |d: usize| KnotVector::new(d, [vec![0.0; d + 1], vec![1.0; d + 1]].concat()).unwrap();
        let index = (0..=p).flat_map(|i| (0..=q).map(move |j| (i, j)));
        let points = index
            .clone()
            .map(|(i, j)| {
                let (x, y) = (i as f64 / p as f64, j as f64 / q as f64);
                [size + x, 0.9 * y - size, size + 0.3 * x * y]
            })
            .collect();
        let weights = index
            .map(|(i, j)| if (i + j) % 2 == 1 { 0.7 } else { 1.0 })
            .collect();
        let net = Net::new(p + 1, q + 1, points).unwrap();
        let weights = Net::new(p + 1, q + 1, weights).unwrap();
        for w in [None, Some(weights)] {
            let s = NurbsSurface::<3>::new(knots(p), knots(q), net.clone(), w).unwrap();
            assert!(!s.far_out());
            let wide = (0..500)
                .map(|k| {
                    let uv = [0.618_033, 0.414_213].map(|g| (f64::from(k) * g).fract());
                    let o = s.point(uv, [Approach::Above; 2]).unwrap();
                    let about = About::Point(o);
                    let j = s.partials_over::<2>(uv.map(Ivl::from), 0, about).unwrap();
                    let x = j.point().map(|x| 0.5 * (x.hi - x.lo));
                    x.into_iter().fold(0.0, f64::max)
                })
                .fold(0.0, f64::max);
            let share = wide / (size * f64::EPSILON * s.roundings());
            assert!(
                (0.8..1.5).contains(&share),
                "({p}, {q}) {}: {share}",
                s.is_rational()
            );
        }
    }
}

/// The piece form over a box inside its span is the box form's bits, and continued past
/// the span it still holds the piece's own polynomial where it is the surface.
#[test]
fn piece_is_over_inside_a_span() {
    for rational in [false, true] {
        let d = data(rational, false);
        let (s, t) = (build(&d), d.exact().unwrap());
        let uv = [Ivl::new(0.1, 0.2), Ivl::new(0.3, 0.4)];
        for about in [About::Origin, About::Middle] {
            let a = s.partials_over_piece::<2>([2, 4], uv, about).unwrap();
            assert_eq!(a, s.partials_over::<2>(uv, 0, about).unwrap());
        }
        // the first u piece over [0.25, 0.75]: the surface on [0.25, 0.5]
        let wide = [Ivl::new(0.25, 0.75), Ivl::new(0.3, 0.4)];
        let j = s
            .partials_over_piece::<2>([2, 4], wide, About::Origin)
            .unwrap();
        check_holds(&t, &j, [Ivl::new(0.25, 0.5), wide[1]], [0.0; 3]);
    }
}

/// Inside the domain the continued enclosure is `partials_over`'s, bit for bit. A box past
/// the domain's end in `u` that crosses the knot line `v = 0.25` (the march's span at a
/// patch's corner on a knot line, booleans/3604) is enclosed on the end piece in `u`, cut at
/// the knot line in `v`: it holds the exact partials of the part inside the domain, and is
/// the hull of the two pieces' enclosures.
#[test]
fn continued_past_the_domain_crosses_knot_lines_inside() {
    for rational in [false, true] {
        let d = data(rational, false);
        let (s, t) = (build(&d), d.exact().unwrap());
        for uv in boxes() {
            if let Ok(j) = s.partials_over::<2>(uv, 0, About::Middle) {
                assert_eq!(
                    j,
                    s.partials_over_continued::<2>(uv, 0, About::Middle)
                        .unwrap()
                );
            }
        }
        let past = [Ivl::new(0.9, 1.05), Ivl::new(0.2, 0.3)];
        assert!(s.partials_over::<2>(past, 0, About::Middle).is_err());
        let j = s
            .partials_over_continued::<2>(past, 0, About::Middle)
            .unwrap();
        check_holds(&t, &j, [Ivl::new(0.9, 1.0), past[1]], [0.0; 3]);
        let below = s
            .partials_over_piece::<2>([3, 3], [past[0], Ivl::new(0.2, 0.25)], About::Middle)
            .unwrap();
        let above = s
            .partials_over_piece::<2>([3, 4], [past[0], Ivl::new(0.25, 0.3)], About::Middle)
            .unwrap();
        assert_eq!(j, hull(&below, &above));
        // A knot line crossed below the continuity asked is refused as inside.
        assert!(
            s.partials_over_continued::<2>(past, 3, About::Middle)
                .is_err()
        );
    }
}

/// An expansion's partials over the box it was taken from are the piece form's bits; over
/// the box grown, its middle, a box beside it and a point off its middle they hold the exact
/// partials. Taken one point wide, it serves boxes at that point and refuses others.
#[test]
fn an_expansion_serves_every_box_about_its_point() {
    let r = Ivl::new;
    for rational in [false, true] {
        for far in [false, true] {
            let d = data(rational, far);
            let (s, t) = (build(&d), d.exact().unwrap());
            let base = [r(0.1, 0.2), r(0.3, 0.4)];
            let m = base.map(Ivl::mid);
            for about in [About::Origin, About::Middle] {
                let e = s.expansion::<2>([2, 4], base, about).unwrap();
                assert_eq!(e.at(), m);
                assert_eq!(
                    e.partials_over(base).unwrap(),
                    s.partials_over_piece::<2>([2, 4], base, about).unwrap()
                );
                for uv in [
                    [r(0.0875, 0.2125), r(0.2875, 0.4125)],
                    m.map(Ivl::from),
                    [r(0.3, 0.45), r(0.5, 0.9)],
                    [Ivl::from(0.12), r(0.3, 0.4)],
                ] {
                    check_holds(&t, &e.partials_over(uv).unwrap(), uv, [0.0; 3]);
                }
            }
            let line = [r(0.1, 0.2), Ivl::from(0.3)];
            let e = s.expansion::<1>([2, 4], line, About::Middle).unwrap();
            assert_eq!(
                e.partials_over(line).unwrap(),
                s.partials_over_piece::<1>([2, 4], line, About::Middle)
                    .unwrap()
            );
            let wider = [r(0.05, 0.25), Ivl::from(0.3)];
            check_holds(&t, &e.partials_over(wider).unwrap(), wider, [0.0; 3]);
            let off = e.partials_over([line[0], r(0.3, 0.31)]).unwrap_err();
            assert_eq!(
                off,
                NurbsSurfaceError::Enclosure(EnclosureCause::OffExpansion {
                    axis: ParamAxis::V,
                    range: [0.3, 0.31],
                    at: 0.3,
                })
            );
            assert_eq!(off.kind(), ErrorKind::Refused);
        }
    }
}

/// Past degree 18 the factorial scale is inexact in doubles and enclosed outward; the
/// enclosure still holds. The scratch is on the heap there.
#[test]
fn high_degrees_hold() {
    for p in [5, 19, 25] {
        for rational in [false, true] {
            let d = bezier(p, rational);
            let (s, t) = (build(&d), d.exact().unwrap());
            assert_eq!(Layout::new(p, 1, 3).total > STACK, p > 7);
            for uv in [
                [Ivl::new(0.3, 0.3), Ivl::new(0.5, 0.5)],
                [Ivl::new(0.4, 0.45), Ivl::new(0.0, 1.0)],
            ] {
                let j = s.partials_over::<3>(uv, 0, About::Middle).unwrap();
                check_holds(&t, &j, uv, [0.0; 3]);
            }
        }
    }
}

#[test]
fn refusals() {
    let s = build(&data(true, false));
    let uv = [Ivl::new(0.1, 0.2), Ivl::new(0.3, 0.4)];
    let cause = |e: NurbsSurfaceError| match e {
        NurbsSurfaceError::Enclosure(c) => c,
        e => panic!("{e:?}"),
    };
    assert!(matches!(
        s.partials_over::<{ MAX_ORDER + 1 }>(uv, 0, About::Origin),
        Err(NurbsSurfaceError::Basis {
            cause: NurbsError::DerivativeOrder { .. },
            ..
        })
    ));
    assert!(matches!(
        s.partials_over_piece::<{ MAX_ORDER + 1 }>([2, 3], uv, About::Origin),
        Err(NurbsSurfaceError::Basis { .. })
    ));
    // spans: below p, empty, past the net; u before v
    for (span, axis, bad) in [
        ([1, 3], ParamAxis::U, 1),
        ([2, 2], ParamAxis::V, 2),
        ([4, 3], ParamAxis::U, 4),
        ([2, 5], ParamAxis::V, 5),
        ([0, 0], ParamAxis::U, 0),
    ] {
        let e = s
            .partials_over_piece::<1>(span, uv, About::Origin)
            .unwrap_err();
        assert_eq!(
            cause(e),
            EnclosureCause::NotAPiece { axis, span: bad },
            "{span:?}"
        );
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    // ranges not finite or reversed, in both forms
    for (bad, axis) in [
        ([Ivl::new(0.2, 0.1), uv[1]], ParamAxis::U),
        ([uv[0], Ivl::new(f64::NAN, 0.5)], ParamAxis::V),
        ([uv[0], Ivl::new(0.5, f64::INFINITY)], ParamAxis::V),
    ] {
        for e in [
            s.partials_over_piece::<1>([2, 3], bad, About::Origin)
                .unwrap_err(),
            s.partials_over::<1>(bad, 0, About::Origin).unwrap_err(),
        ] {
            assert!(
                matches!(cause(e), EnclosureCause::BoxNotFinite { axis: a, .. } if a == axis),
                "{e:?}"
            );
        }
    }
    // outside the domain
    let e = s
        .partials_over::<1>([uv[0], Ivl::new(0.5, 1.5)], 0, About::Origin)
        .unwrap_err();
    assert_eq!(
        cause(e),
        EnclosureCause::BoxOutside {
            axis: ParamAxis::V,
            range: [0.5, 1.5],
            domain: [0.0, 1.0],
        }
    );
    // the u knot 0.5 is C1 (degree 2, multiplicity 1), the v knot 0.25 C2
    let across = [Ivl::new(0.4, 0.6), Ivl::new(0.2, 0.3)];
    assert!(s.partials_over::<1>(across, 1, About::Origin).is_ok());
    let e = s.partials_over::<1>(across, 2, About::Origin).unwrap_err();
    assert_eq!(
        cause(e),
        EnclosureCause::BelowContinuity {
            axis: ParamAxis::U,
            knot: 0.5,
            continuity: 1,
            needed: 2,
        }
    );
    let e = s
        .partials_over::<1>([Ivl::new(0.4, 0.45), across[1]], 3, About::Origin)
        .unwrap_err();
    assert!(matches!(
        cause(e),
        EnclosureCause::BelowContinuity {
            axis: ParamAxis::V,
            continuity: 2,
            ..
        }
    ));
    // a knot at the end of a range is not crossed
    assert!(
        s.partials_over::<1>([Ivl::new(0.5, 0.6), Ivl::new(0.0, 0.25)], 9, About::Origin)
            .is_ok()
    );
}

/// Weights 1000 at the ends of a row of degree 9 and 0.001 between, over the whole
/// domain: the weight at the middle is small against its derivatives, and the form cannot
/// prove it positive.
#[test]
fn weights_not_proved_positive() {
    let mut d = bezier(9, true);
    for (k, w) in d.weights.as_mut().unwrap().iter_mut().enumerate() {
        *w = if k / 2 == 0 || k / 2 == 9 {
            1000.0
        } else {
            0.001
        };
    }
    let s = build(&d);
    let e = s
        .partials_over::<1>([Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0)], 0, About::Origin)
        .unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { .. })
        ),
        "{e:?}"
    );
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    // The failed weight interval is identical before and after an expansion
    // keeps the table at the same middle.
    let fresh = build(&d);
    let uv = [Ivl::new(0.0, 1.0); 2];
    let failed = || {
        let e = fresh
            .partials_over_piece::<0>([9, 1], uv, About::Middle)
            .unwrap_err();
        let NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { weight }) = e else {
            panic!("{e:?}");
        };
        [weight.lo.to_bits(), weight.hi.to_bits()]
    };
    let bits = failed();
    let _ = fresh.expansion::<1>([9, 1], uv, About::Middle).unwrap();
    assert_eq!(failed(), bits);
    // a point box proves them
    assert!(
        s.partials_over::<1>([Ivl::from(0.5), Ivl::from(0.5)], 0, About::Origin)
            .is_ok()
    );
}

/// The cuts of a range: the parts between the knots strictly inside, their spans, and both
/// spans for a point on an inner knot.
#[test]
fn cuts_of_ranges() {
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let parts = |lo: f64, hi: f64| -> Vec<([f64; 2], usize)> {
        cuts(ParamAxis::U, &k, Ivl::new(lo, hi), 0)
            .unwrap()
            .map(|(t, s)| ([t.lo, t.hi], s))
            .collect()
    };
    assert_eq!(
        parts(0.0, 1.0),
        [([0.0, 0.25], 2), ([0.25, 0.5], 3), ([0.5, 1.0], 5)]
    );
    assert_eq!(parts(0.25, 0.5), [([0.25, 0.5], 3)]);
    assert_eq!(parts(0.1, 0.3), [([0.1, 0.25], 2), ([0.25, 0.3], 3)]);
    assert_eq!(parts(0.5, 0.5), [([0.5, 0.5], 3), ([0.5, 0.5], 5)]);
    assert_eq!(parts(0.0, 0.0), [([0.0, 0.0], 2)]);
    assert_eq!(parts(1.0, 1.0), [([1.0, 1.0], 5)]);
    assert_eq!(parts(0.3, 0.3), [([0.3, 0.3], 3)]);
    assert!(cuts(ParamAxis::U, &k, Ivl::new(0.1, 0.6), 1).is_err());
    assert!(cuts(ParamAxis::U, &k, Ivl::new(0.1, 0.3), 1).is_ok());
}

/// The enclosure as the pin sums it (before `SM12b`, research 73 §30): every product of the
/// two directions' factors, `Σ_i Σ_j (N_a,i N_b,j) P_ij` and `Σ_i Σ_j H^(i,j) (du dv)`, no
/// shortcut. The reference the regrouped sums are compared with.
fn pin_order<const N: usize>(
    s: &NurbsSurface<3>,
    [ku, kv]: [usize; 2],
    [u, v]: [Ivl; 2],
    about: About<3>,
) -> Result<SurfaceJet<[Ivl; 3], N>> {
    const D: usize = 3;
    let (p, q) = (
        s.knot_vector(ParamAxis::U).degree(),
        s.knot_vector(ParamAxis::V).degree(),
    );
    let lay = Layout::new(p, q, D);
    let mut buf = vec![IZ; lay.total];
    let (nu, rest) = buf.split_at_mut(lay.nu);
    let (nv, rest) = rest.split_at_mut(lay.nv);
    let (work, rest) = rest.split_at_mut(lay.work);
    let (hm, rest) = rest.split_at_mut(lay.hm);
    let (pu, pv) = rest.split_at_mut(p + 1);
    let um = 0.5 * (u.lo + u.hi);
    let vm = 0.5 * (v.lo + v.hi);
    ders_basis(s.knots(ParamAxis::U), ku, p, p, Ivl::from(um), nu, work);
    work.fill(IZ);
    ders_basis(s.knots(ParamAxis::V), kv, q, q, Ivl::from(vm), nv, work);
    let st = D + 1;
    let rational = s.weighted_points().zip(s.weights());
    for i in 0..=p {
        for j in 0..=q {
            let (row, col) = (ku + i - p, kv + j - q);
            let (point, w) = match rational {
                Some((wp, wn)) => (*wp.get(row, col).unwrap(), *wn.get(row, col).unwrap()),
                None => (*s.points().get(row, col).unwrap(), 1.0),
            };
            for a in 0..=p {
                for b in 0..=q {
                    let c = get(nu, a * (p + 1) + i) * get(nv, b * (q + 1) + j);
                    let at = (a * (q + 1) + b) * st;
                    for e in 0..D {
                        hm[at + e] = hm[at + e] + c * Ivl::from(point[e]);
                    }
                    hm[at + D] = hm[at + D] + c * Ivl::from(w);
                }
            }
        }
    }
    let (o, add_back) = match about {
        About::Origin => (None, false),
        About::Point(o) => (Some(o), false),
        About::Middle => {
            let w = hm[D].mid();
            let o: [f64; D] = core::array::from_fn(|e| hm[e].mid() / w);
            let finite = o.iter().all(|x| x.is_finite());
            (finite.then_some(o), finite)
        }
    };
    if let Some(o) = o {
        if rational.is_some() {
            for h in hm.chunks_exact_mut(st) {
                for e in 0..D {
                    h[e] = h[e] - Ivl::from(o[e]) * h[D];
                }
            }
        } else {
            for e in 0..D {
                hm[e] = hm[e] - Ivl::from(o[e]);
            }
        }
    }
    powers(pu, u - Ivl::from(um));
    powers(pv, v - Ivl::from(vm));
    let mut av: SurfaceJet<[Ivl; D], N> = SurfaceJet::from_fn(|_, _| [IZ; D]);
    let mut wv: SurfaceJet<Ivl, N> = SurfaceJet::from_fn(|_, _| IZ);
    for a in 0..=N {
        for b in 0..=N - a {
            let mut h = [IZ; D];
            let mut hw = IZ;
            for i in a..=p {
                for j in b..=q {
                    let c = get(pu, i - a) * get(pv, j - b);
                    let at = (i * (q + 1) + j) * st;
                    for e in 0..D {
                        h[e] = h[e] + hm[at + e] * c;
                    }
                    hw = hw + hm[at + D] * c;
                }
            }
            *av.get_mut(a, b).unwrap() = h;
            *wv.get_mut(a, b).unwrap() = hw;
        }
    }
    let mut out = if rational.is_some() {
        quotient(&av, &wv, [N, N])?
    } else {
        av
    };
    if let (true, Some(o)) = (add_back, o) {
        let pt = out.get_mut(0, 0).unwrap();
        for e in 0..D {
            pt[e] = pt[e] + Ivl::from(o[e]);
        }
    }
    Ok(out)
}

/// `SplitMix64`, for the random surfaces and boxes.
struct Mix(u64);

impl Mix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.unit()
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// A random surface: degrees 1 to 4 each way, up to two interior knots (one maybe double),
/// points in a box maybe far from the origin, weights in `[0.3, 3]` when rational.
fn random_surface(rng: &mut Mix) -> SurfaceData<3> {
    let knots = |p: usize, rng: &mut Mix| {
        let mut inner: Vec<f64> = (0..rng.below(3)).map(|_| rng.range(0.05, 0.95)).collect();
        if !inner.is_empty() && rng.below(3) == 0 && p > 1 {
            inner.push(inner[0]);
        }
        inner.sort_by(f64::total_cmp);
        let (a, len) = (rng.range(-2.0, 1.0), rng.range(0.5, 4.0));
        let map = |t: f64| a + t * len;
        let mut k = vec![map(0.0); p + 1];
        k.extend(inner.into_iter().map(map));
        k.extend(vec![map(1.0); p + 1]);
        k
    };
    let (p, q) = (1 + rng.below(4), 1 + rng.below(4));
    let knots_u = knots(p, rng);
    let knots_v = knots(q, rng);
    let (rows, cols) = (knots_u.len() - p - 1, knots_v.len() - q - 1);
    let shift = if rng.below(3) == 0 { 1e3 } else { 0.0 };
    let points = (0..rows * cols)
        .map(|_| core::array::from_fn(|_| shift + rng.range(-5.0, 5.0)))
        .collect();
    let rational = rng.below(2) == 0;
    let weights = (0..rows * cols).map(|_| rng.range(0.3, 3.0)).collect();
    SurfaceData {
        degrees: (p, q),
        knots_u,
        knots_v,
        points,
        weights: rational.then_some(weights),
    }
}

/// A random range inside the span `[a, b]`: the whole span, a part, a narrow one, a point
/// (inside or at an end).
fn random_range(a: f64, b: f64, rng: &mut Mix) -> Ivl {
    let t = rng.range(a, b);
    match rng.below(5) {
        0 => Ivl::new(a, b),
        1 => {
            let s = rng.range(a, b);
            Ivl::new(t.min(s), t.max(s))
        }
        2 => Ivl::new(t, (t + 1e-4 * (b - a)).min(b)),
        3 => Ivl::from(t),
        _ => Ivl::from(if rng.below(2) == 0 { a } else { b }),
    }
}

/// `n` points of `[lo, hi]` evenly, the ends among them.
fn dense(t: Ivl, n: usize) -> Vec<f64> {
    if t.lo == t.hi {
        return vec![t.lo];
    }
    let mut s: Vec<f64> = (0..n)
        .map(|k| t.lo + (t.hi - t.lo) * (k as f64 / (n - 1) as f64))
        .collect();
    s.push(t.hi);
    s.retain(|x| t.lo <= *x && *x <= t.hi);
    s.dedup();
    s
}

/// The regrouped sums (`SM12b`) against the truth and against the pin's order, on random
/// surfaces and boxes: every interval holds the exact partial at a 7 × 7 grid of the box
/// (the piece's own side at a span's ends), and lies inside the pin-order interval but
/// for rounding (half its width and `2^-40` of its magnitude), and no more than
/// `real_wider` times as wide where the width is the box's own spread (past a billionth of
/// the net's size). Prints how the widths compare; the number of boxes.
fn regrouped_against_truth<const N: usize>(seed: u64, surfaces: usize, real_wider: f64) -> usize {
    let mut rng = Mix(seed);
    let (mut narrower, mut wider, mut same) = (0usize, 0usize, 0usize);
    let mut worst_ratio = 0.0f64;
    let mut log_sum = 0.0f64;
    let mut ratios = 0usize;
    let mut excess = 0.0f64;
    // the worst ratio where the pin interval is wider than a billionth of the net's size
    // (the box's own spread, not rounding)
    let mut worst_real = 0.0f64;
    let mut boxes = 0usize;
    for _ in 0..surfaces {
        let d = random_surface(&mut rng);
        let s = build(&d);
        let t = stored(&s);
        let (p, q) = d.degrees;
        let scale = d
            .points
            .iter()
            .flatten()
            .fold(0.0f64, |m, x| m.max(x.abs()));
        let spans_u: Vec<usize> = (p..d.knots_u.len() - p - 1)
            .filter(|&k| d.knots_u[k] < d.knots_u[k + 1])
            .collect();
        let spans_v: Vec<usize> = (q..d.knots_v.len() - q - 1)
            .filter(|&k| d.knots_v[k] < d.knots_v[k + 1])
            .collect();
        for _ in 0..6 {
            let ku = spans_u[rng.below(spans_u.len())];
            let kv = spans_v[rng.below(spans_v.len())];
            let (ua, ub) = (d.knots_u[ku], d.knots_u[ku + 1]);
            let (va, vb) = (d.knots_v[kv], d.knots_v[kv + 1]);
            let uv = [
                random_range(ua, ub, &mut rng),
                random_range(va, vb, &mut rng),
            ];
            let o = s
                .point([uv[0].mid(), uv[1].mid()], [Approach::Above; 2])
                .unwrap();
            let about = [About::Origin, About::Point(o), About::Middle][rng.below(3)];
            let new = s.partials_over_piece::<N>([ku, kv], uv, about);
            let old = pin_order::<N>(&s, [ku, kv], uv, about);
            let (new, old) = match (new, old) {
                (Ok(n), Ok(o)) => (n, o),
                // the weights not proved positive over a wide box: the same in both forms
                // but for rounding at the margin
                (Err(_), Err(_)) => continue,
                (n, o) => panic!("{uv:?}: {n:?} against {o:?}"),
            };
            boxes += 1;
            // the truth on a grid, on the piece's side at its span's ends
            let off = if let About::Point(o) = about {
                o
            } else {
                [0.0; 3]
            };
            let side = |x: f64, a: f64| {
                if x == a {
                    tk::Side::Above
                } else {
                    tk::Side::Below
                }
            };
            for x in dense(uv[0], 7) {
                for y in dense(uv[1], 7) {
                    let want = t.derivs((x, y), (side(x, ua), side(y, va)), N).unwrap();
                    for a in 0..=N {
                        for b in 0..=N - a {
                            let w = &want.get(a, b).unwrap().exact;
                            let g = new.get(a, b).unwrap();
                            for e in 0..3 {
                                let we = if (a, b) == (0, 0) {
                                    &w[e] - &Rat::from_f64(off[e]).unwrap()
                                } else {
                                    w[e].clone()
                                };
                                assert!(
                                    holds(g[e], &we),
                                    "{uv:?} ({x}, {y}) ({a},{b})[{e}]: {:?} {}",
                                    g[e],
                                    we.to_f64()
                                );
                            }
                        }
                    }
                }
            }
            // inside the pin order up to rounding
            for ((ab, n), (_, o)) in new.iter().zip(old.iter()) {
                for (n, o) in n.iter().zip(o) {
                    // In exact interval arithmetic the factored sums lie inside the pin's,
                    // so only the new form's own rounding can stick out; it is about the
                    // pin's, at most half the pin interval's width (all of it where a sum
                    // cancels), and 2^-40 of its size besides.
                    let slack = (o.hi - o.lo) / 2.0 + o.mag() * (f64::EPSILON * 4096.0) + 1e-290;
                    assert!(
                        o.lo - slack <= n.lo && n.hi <= o.hi + slack,
                        "{uv:?} {ab:?}: {n:?} not inside {o:?}"
                    );
                    if o.hi > o.lo {
                        excess = excess.max((o.lo - n.lo).max(n.hi - o.hi) / (o.hi - o.lo));
                    }
                    let (wn, wo) = (n.hi - n.lo, o.hi - o.lo);
                    if wn < wo {
                        narrower += 1;
                    } else if wn > wo {
                        wider += 1;
                    } else {
                        same += 1;
                    }
                    if wo > 1e-9 * scale {
                        worst_real = worst_real.max(wn / wo);
                    }
                    if wo > 0.0 && wn > 0.0 {
                        worst_ratio = worst_ratio.max(wn / wo);
                        log_sum += scx_num::fmath::ln(wn / wo);
                        ratios += 1;
                    }
                }
            }
        }
    }
    let geo = scx_num::fmath::exp(log_sum / ratios.max(1) as f64);
    eprintln!(
        "N = {N}, {boxes} boxes: widths narrower {narrower}, same {same}, wider {wider}; new / old \
         geometric mean {geo:.4}, worst {worst_ratio:.4} (where the width is the box's, not rounding: \
         {worst_real:.6}); worst excess past the pin order \
         {excess:.3e} of its width"
    );
    assert!(worst_real <= real_wider, "{worst_real}");
    boxes
}

#[test]
fn regrouped_sums_hold_the_truth_and_lie_inside_the_pin_order() {
    // wider than the pin's only by rounding
    let boxes = regrouped_against_truth::<2>(0x5eed_12b0, 60, 1.0 + 1e-6);
    assert!(boxes > 200, "{boxes}");
}

/// Past the degrees (`N = 4` over degrees 1 to 4), where the quotient leaves out the weight
/// partials that are exactly 0 (`w^(i,j)`, `i > p` or `j > q`): the partials still hold the
/// truth and lie inside the pin's full form, which takes every term. The widths are the same
/// with every term taken (a `[0, 0]` term widens by about 1e-300); the regrouped Taylor sums
/// themselves are up to 0.5% wider than the pin order's on a few entries at this order.
#[test]
fn past_the_degrees_the_quotient_holds_the_truth() {
    let boxes = regrouped_against_truth::<4>(0x5eed_5d30, 20, 1.01);
    assert!(boxes > 60, "{boxes}");
}

/// `ders_basis` reads no slot of `work` it has not written in the same call, so the bases
/// are the same bits whatever `work` held: zero, NaN, or finite junk. Every degree to 12,
/// on clamped knots with repeated and uneven interior knots, at span ends and inside.
#[test]
fn work_contents_never_reach_the_bases() {
    for p in 0..=12_usize {
        let mut knots = vec![0.0; p + 1];
        knots.extend([0.125, 0.3, 0.3, 0.71, 0.9]);
        knots.extend(vec![1.0; p + 1]);
        let w = p + 1;
        let len = w * w + 4 * w;
        for k in p..knots.len() - p - 1 {
            if knots[k] == knots[k + 1] {
                continue;
            }
            for x in [knots[k], 0.5 * (knots[k] + knots[k + 1]), knots[k + 1]] {
                let x = Ivl::from(x);
                let run = |fill: Ivl| {
                    let mut ders = vec![IZ; w * w];
                    let mut work = vec![fill; len];
                    ders_basis(&knots, k, p, p, x, &mut ders, &mut work);
                    ders
                };
                let zero = run(IZ);
                for fill in [Ivl::new(f64::NAN, f64::NAN), Ivl::new(-3.5, 7.25)] {
                    let other = run(fill);
                    for (a, b) in zero.iter().zip(&other) {
                        assert!(
                            a.lo.to_bits() == b.lo.to_bits() && a.hi.to_bits() == b.hi.to_bits(),
                            "p {p}, k {k}, x {x:?}: {a:?} against {b:?}"
                        );
                    }
                }
            }
        }
    }
}

/// SD296: `ders_basis` stopped at the order `n` gives rows `0..=n` the same bits as the
/// whole A2.3 (`n = p`), and writes no row past `n`: every degree to 12 and every `n`, on
/// clamped knots with repeated and uneven interior knots, at span ends and inside. So a
/// point's enclosure, which reads only row 0, is the same bits as before the stop.
#[test]
fn bases_stopped_at_an_order_are_the_whole_bases_bits() {
    let marker = Ivl::new(-3.5, 7.25);
    for p in 0..=12_usize {
        let mut knots = vec![0.0; p + 1];
        knots.extend([0.125, 0.3, 0.3, 0.71, 0.9]);
        knots.extend(vec![1.0; p + 1]);
        let w = p + 1;
        let len = w * w + 4 * w;
        for k in p..knots.len() - p - 1 {
            if knots[k] == knots[k + 1] {
                continue;
            }
            for x in [knots[k], 0.5 * (knots[k] + knots[k + 1]), knots[k + 1]] {
                let x = Ivl::from(x);
                let run = |n: usize| {
                    let mut ders = vec![marker; w * w];
                    let mut work = vec![IZ; len];
                    ders_basis(&knots, k, p, n, x, &mut ders, &mut work);
                    ders
                };
                let whole = run(p);
                for n in 0..p {
                    let part = run(n);
                    for (i, (a, b)) in whole.iter().zip(&part).enumerate() {
                        let b_want = if i / w <= n { *a } else { marker };
                        assert!(
                            b.lo.to_bits() == b_want.lo.to_bits()
                                && b.hi.to_bits() == b_want.hi.to_bits(),
                            "p {p}, n {n}, k {k}, x {x:?}, entry {i}: {b:?} against {b_want:?}"
                        );
                    }
                }
            }
        }
    }
}

/// PF826: along a direction with a period, a box on another copy of the domain is read on
/// the domain a whole number of periods over, and its partials are the domain's there. A
/// box across the cut, or of a surface with no period, is refused as before.
#[test]
fn a_box_on_another_copy_is_read_on_the_domain() {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let open = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
    let closed = open.clone().with_period(ParamAxis::U).unwrap();
    let v = Ivl::new(0.25, 0.75);
    let own = closed
        .partials_over::<2>([Ivl::new(0.5, 1.5), v], 0, About::Middle)
        .unwrap();
    for turn in [-2.0, -1.0, 1.0, 3.0] {
        let u = Ivl::new(0.5 + 3.0 * turn, 1.5 + 3.0 * turn);
        let there = closed.partials_over::<2>([u, v], 0, About::Middle).unwrap();
        for (i, k) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1)] {
            let (a, b) = (own.get(i, k).unwrap(), there.get(i, k).unwrap());
            for c in 0..3 {
                assert!(
                    (a[c].lo - b[c].lo).abs() < 1e-9 && (a[c].hi - b[c].hi).abs() < 1e-9,
                    "turn {turn}, ({i}, {k})[{c}]: {:?} against {:?}",
                    b[c],
                    a[c]
                );
            }
        }
    }
    let outside = |s: &NurbsSurface<3>, lo: f64, hi: f64| {
        matches!(
            s.partials_over::<1>([Ivl::new(lo, hi), v], 0, About::Middle),
            Err(NurbsSurfaceError::Enclosure(
                EnclosureCause::BoxOutside { .. }
            ))
        )
    };
    assert!(outside(&closed, 2.5, 3.5));
    assert!(outside(&closed, -1.0, 4.5));
    assert!(outside(&open, 3.5, 4.5));
}

/// PF2736: `partials_over_copies` reads a box across the cut as its two parts' hull and a
/// box a period or more wide as the whole domain, where `partials_over` refuses both; on
/// the domain it is `partials_over` with continuity 0, and a surface with no period still
/// refuses a box past its domain.
#[test]
fn a_box_across_the_cut_is_read_copy_for_copy() {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ring = [[2.0, 0.0], [2.0, 3.0], [-2.0, 3.0], [-2.0, 0.0], [2.0, 0.0]];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let open = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
    let closed = open.clone().with_period(ParamAxis::U).unwrap();
    let v = Ivl::new(0.25, 0.75);
    let over = |lo: f64, hi: f64| {
        closed
            .partials_over::<2>([Ivl::new(lo, hi), v], 0, About::Middle)
            .unwrap()
    };
    let copies = |lo: f64, hi: f64| {
        closed
            .partials_over_copies::<2>([Ivl::new(lo, hi), v], About::Middle)
            .unwrap()
    };
    let near = |a: &SurfaceJet<[Ivl; 3], 2>, b: &SurfaceJet<[Ivl; 3], 2>, what: &str| {
        for (i, k) in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1)] {
            let (a, b) = (a.get(i, k).unwrap(), b.get(i, k).unwrap());
            for c in 0..3 {
                assert!(
                    (a[c].lo - b[c].lo).abs() < 1e-9 && (a[c].hi - b[c].hi).abs() < 1e-9,
                    "{what}, ({i}, {k})[{c}]: {:?} against {:?}",
                    a[c],
                    b[c]
                );
            }
        }
    };
    // Across the cut, on any copy: the hull of the end's part and the start's.
    let parts = hull(&over(2.5, 3.0), &over(0.0, 0.5));
    for turn in [-1.0, 0.0, 2.0] {
        let (lo, hi) = (2.5 + 3.0 * turn, 3.5 + 3.0 * turn);
        assert!(
            closed
                .partials_over::<2>([Ivl::new(lo, hi), v], 0, About::Middle)
                .is_err()
        );
        near(&copies(lo, hi), &parts, "across the cut");
    }
    // A period or more wide: the whole domain.
    let whole = over(0.0, 3.0);
    for (lo, hi) in [(-1.0, 2.0), (-1.0, 4.5), (0.5, 7.0)] {
        near(&copies(lo, hi), &whole, "a period wide");
    }
    // On the domain, or on one other copy: as `partials_over`.
    near(&copies(0.5, 1.5), &over(0.5, 1.5), "on the domain");
    near(&copies(3.5, 4.5), &over(0.5, 1.5), "on the next copy");
    // No period: past the domain is refused.
    assert!(matches!(
        open.partials_over_copies::<1>([Ivl::new(2.5, 3.5), v], About::Middle),
        Err(NurbsSurfaceError::Enclosure(
            EnclosureCause::BoxOutside { .. }
        ))
    ));
}

/// The quarter-torus corner patch of the SolidCraft case 2903 (a rim round meeting a wall
/// round: weights 1, 0.71, 0.5), one biquadratic span.
fn corner_patch() -> NurbsSurface<3> {
    let s2 = core::f64::consts::FRAC_1_SQRT_2;
    let h: [[[f64; 4]; 3]; 3] = [
        [
            [54.0, 36.0, 3.0, 1.0],
            [54.0 * s2, 37.0 * s2, 3.0 * s2, s2],
            [54.0, 37.0, 4.0, 1.0],
        ],
        [
            [56.0 * s2, 36.0 * s2, 3.0 * s2, s2],
            [28.5, 18.5, 1.5, 0.5],
            [57.0 * s2, 37.0 * s2, 4.0 * s2, s2],
        ],
        [
            [56.0, 34.0, 3.0, 1.0],
            [57.0 * s2, 34.0 * s2, 3.0 * s2, s2],
            [57.0, 34.0, 4.0, 1.0],
        ],
    ];
    let (mut wp, mut w) = (vec![], vec![]);
    for c in h.iter().flatten() {
        wp.push([c[0], c[1], c[2]]);
        w.push(c[3]);
    }
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::from_homogeneous(
        k(),
        k(),
        Net::new(3, 3, wp).unwrap(),
        Net::new(3, 3, w).unwrap(),
    )
    .unwrap()
}

/// PF1554: over the corner box `[0, 0.352]^2` of the 2903 corner patch the Taylor form's
/// first partials leave the chart determinant `det [S_u.e1 S_u.e2; S_v.e1 S_v.e2]` (frame of
/// the corner's tangent plane) straddling 0, so no chart is proved; the tight form proves it
/// over the one box, inside the hull of the exact values on a grid.
#[test]
fn the_tight_form_proves_the_corner_chart_over_one_box() {
    let s = corner_patch();
    let span = [2, 2];
    let at = s
        .partials_over_piece::<1>(span, [Ivl::from(0.0); 2], About::Origin)
        .unwrap();
    let mid = |x: [Ivl; 3]| x.map(Ivl::mid);
    let (su, sv) = (mid(at.get(1, 0).unwrap()), mid(at.get(0, 1).unwrap()));
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let unit = |a: [f64; 3]| {
        let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
        a.map(|x| x / l)
    };
    let n = unit(cross(su, sv));
    let e1 = unit(su);
    let e2 = cross(n, e1);
    let dot = |a: [Ivl; 3], e: [f64; 3]| {
        a[0] * Ivl::from(e[0]) + a[1] * Ivl::from(e[1]) + a[2] * Ivl::from(e[2])
    };
    let det = |j: &SurfaceJet<[Ivl; 3], 2>| {
        let (a, b) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
        dot(a, e1) * dot(b, e2) - dot(a, e2) * dot(b, e1)
    };
    let bx = [Ivl::new(0.0, 0.352); 2];
    let taylor = det(&s.partials_over_piece::<2>(span, bx, About::Middle).unwrap());
    let tight = det(&s.partials_over_piece_tight::<2>(span, bx).unwrap());
    assert!(taylor.lo < 0.0, "{taylor:?}");
    assert!(tight.lo > 3.0 && tight.hi < 8.0, "{tight:?}");
    for x in dense(bx[0], 9) {
        for y in dense(bx[1], 9) {
            let j = s.partials_over_piece::<2>(span, [Ivl::from(x), Ivl::from(y)], About::Origin);
            let d = det(&j.unwrap()).mid();
            assert!(
                tight.lo <= d && d <= tight.hi,
                "({x}, {y}): {d} outside {tight:?}"
            );
        }
    }
}

/// The Bernstein form alone (PF1554) against the truth on random surfaces and boxes: every
/// interval holds the exact partial at a 7 × 7 grid of the box (the piece's own side at a
/// span's ends). And the tight form lies inside the Taylor form, fails exactly where it does,
/// and on rational boxes of real width is narrower on the whole. The number of boxes the
/// Bernstein form served.
fn bernstein_against_truth<const N: usize>(seed: u64, surfaces: usize) -> usize {
    let mut rng = Mix(seed);
    let (mut served, mut log_sum, mut ratios) = (0usize, 0.0f64, 0usize);
    for _ in 0..surfaces {
        let d = random_surface(&mut rng);
        let (s, t) = (build(&d), d.exact().unwrap());
        let (p, q) = d.degrees;
        let spans_u: Vec<usize> = (p..d.knots_u.len() - p - 1)
            .filter(|&k| d.knots_u[k] < d.knots_u[k + 1])
            .collect();
        let spans_v: Vec<usize> = (q..d.knots_v.len() - q - 1)
            .filter(|&k| d.knots_v[k] < d.knots_v[k + 1])
            .collect();
        for _ in 0..6 {
            let ku = spans_u[rng.below(spans_u.len())];
            let kv = spans_v[rng.below(spans_v.len())];
            let (ua, ub) = (d.knots_u[ku], d.knots_u[ku + 1]);
            let (va, vb) = (d.knots_v[kv], d.knots_v[kv + 1]);
            let uv = [
                random_range(ua, ub, &mut rng),
                random_range(va, vb, &mut rng),
            ];
            let taylor = s.partials_over_piece::<N>([ku, kv], uv, About::Middle);
            let tight = s.partials_over_piece_tight::<N>([ku, kv], uv);
            let (taylor, tight) = match (taylor, tight) {
                (Ok(a), Ok(b)) => (a, b),
                (Err(a), Err(b)) => {
                    assert_eq!(a, b);
                    continue;
                }
                (a, b) => panic!("{uv:?}: {a:?} against {b:?}"),
            };
            for ((ab, x), (_, y)) in tight.iter().zip(taylor.iter()) {
                for (x, y) in x.iter().zip(&y) {
                    assert!(
                        y.lo <= x.lo && x.hi <= y.hi,
                        "{uv:?} {ab:?}: {x:?} not inside {y:?}"
                    );
                    let (wx, wy) = (x.hi - x.lo, y.hi - y.lo);
                    if d.weights.is_some()
                        && uv[0].lo < uv[0].hi
                        && uv[1].lo < uv[1].hi
                        && wy > 0.0
                        && wx > 0.0
                    {
                        log_sum += scx_num::fmath::ln(wx / wy);
                        ratios += 1;
                    }
                }
            }
            let Some(bern) = s.bernstein_partials::<N>([ku, kv], uv) else {
                continue;
            };
            served += 1;
            let side = |x: f64, a: f64| {
                if x == a {
                    tk::Side::Above
                } else {
                    tk::Side::Below
                }
            };
            for x in dense(uv[0], 7) {
                for y in dense(uv[1], 7) {
                    let want = t.derivs((x, y), (side(x, ua), side(y, va)), N).unwrap();
                    for a in 0..=N {
                        for b in 0..=N - a {
                            let w = &want.get(a, b).unwrap().exact;
                            let g = bern.get(a, b).unwrap();
                            for e in 0..3 {
                                assert!(
                                    holds(g[e], &w[e]),
                                    "{uv:?} ({x}, {y}) ({a},{b})[{e}]: {:?} {}",
                                    g[e],
                                    w[e].to_f64()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    let geo = scx_num::fmath::exp(log_sum / ratios.max(1) as f64);
    eprintln!(
        "N = {N}: Bernstein form on {served} boxes; tight / Taylor width on rational boxes, geometric mean {geo:.4} over {ratios}"
    );
    assert!(geo < 1.0, "{geo}");
    served
}

#[test]
fn the_bernstein_form_holds_the_truth_and_tightens_the_taylor_form() {
    assert!(bernstein_against_truth::<2>(0x5eed_1554, 60) > 100);
    assert!(bernstein_against_truth::<1>(0x5eed_1555, 40) > 60);
}

#[test]
fn basis_derivatives_hold_the_bernstein_values() {
    // A quadratic Bezier direction at 1/2: the bases (1/4, 1/2, 1/4), their derivatives
    // (-1, 0, 1) and second derivatives (2, -4, 2) (closed form), each held by an interval a
    // few ulps wide (outward rounding).
    let s = build(&bezier(2, false));
    let rows = s.basis_derivatives(ParamAxis::U, 2, 0.5).unwrap();
    let want = [[0.25, 0.5, 0.25], [-1.0, 0.0, 1.0], [2.0, -4.0, 2.0]];
    for (row, w) in rows.iter().zip(want) {
        for (&i, x) in row.iter().zip(w) {
            assert!(
                i.lo <= x && x <= i.hi && i.hi - i.lo <= 1e-13,
                "{i:?} vs {x}"
            );
        }
    }
    assert!(matches!(
        s.basis_derivatives(ParamAxis::U, 1, 0.5),
        Err(NurbsSurfaceError::Enclosure(
            EnclosureCause::NotAPiece { .. }
        ))
    ));
    assert!(matches!(
        s.basis_derivatives(ParamAxis::U, 2, f64::NAN),
        Err(NurbsSurfaceError::Enclosure(
            EnclosureCause::BoxNotFinite { .. }
        ))
    ));
}

/// A ring of degree 1 along u (period 0.7, which no binary fraction divides), degree 1
/// across v; the cut sits in the middle of a straight side. Row 1 is row 0 plus (0, -1, 1);
/// the end column's row 1 is moved by `gap` in y (closed only to the stated scale), and
/// column 2 carries weight `w`.
fn ring_of_period_0_7(gap: f64, w: f64) -> NurbsSurface<3> {
    let u = KnotVector::new(1, vec![0.0, 0.0, 0.175, 0.35, 0.525, 0.7, 0.7]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let cols = [(5.0, 0.0), (10.0, 0.0), (5.0, 10.0), (0.0, 0.0), (5.0, 0.0)];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, &(x, y)) in cols.iter().enumerate() {
        let g = if i == 4 { gap } else { 0.0 };
        points.push([x, y, 0.0]);
        points.push([x, y - 1.0 - g, 1.0]);
        let wi = if i == 2 { w } else { 1.0 };
        weights.extend([wi, wi]);
    }
    let wn = (w != 1.0).then(|| Net::new(5, 2, weights).unwrap());
    NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), wn)
        .unwrap()
        .with_stated_period(ParamAxis::U)
        .unwrap()
}

/// The order-1 partials at points of the box (both sides of each u) that the enclosure of
/// `partials_over_copies` misses.
fn copies_misses(s: &NurbsSurface<3>, uv: [Ivl; 2], n: u32) -> Vec<String> {
    let enc = s.partials_over_copies::<1>(uv, About::Middle).unwrap();
    let [u, v] = uv;
    let mut us: Vec<f64> = (0..=n)
        .map(|k| u.lo + (u.hi - u.lo) * f64::from(k) / f64::from(n))
        .collect();
    us.extend([u.lo, u.hi]);
    let mut out = Vec::new();
    for &uu in &us {
        for k in 0..=4 {
            let vv = v.lo + (v.hi - v.lo) * f64::from(k) / 4.0;
            for side in [Approach::Below, Approach::Above] {
                let j = s.jet::<1>([uu, vv], [side, Approach::Above]).unwrap();
                for (a, b) in [(0, 0), (1, 0), (0, 1)] {
                    let (x, e) = (j.get(a, b).unwrap(), enc.get(a, b).unwrap());
                    for c in 0..3 {
                        if !(e[c].lo <= x[c] && x[c] <= e[c].hi) {
                            out.push(format!(
                                "u {uu:?} v {vv} {side:?} ({a},{b})[{c}] {} not in {:?}",
                                x[c], e[c]
                            ));
                        }
                    }
                }
            }
        }
    }
    out
}

/// PF2736 review (oc-review-1): over a ring closed only to its stated scale, the enclosure
/// of a box on any copy, across the cut or a period wide holds the partials read at every
/// point of it. The box starting at 3.4999999999999996 lies 1.8e-16 below copy 5's cut,
/// where lo / 0.7 rounds to 5: before `ParamDomain::wrapped` stepped back a copy, the end
/// side was dropped and the end column's cross partial (-1.0000001) fell outside.
#[test]
fn copies_hold_the_partials_of_a_ring_closed_to_its_scale() {
    let lo = 3.499_999_999_999_999_6_f64;
    assert!(lo < 3.5 && (lo / 0.7).floor() == 5.0);
    let v = Ivl::new(0.0, 0.25);
    for (name, s) in [
        ("exact", ring_of_period_0_7(0.0, 1.0)),
        ("gap 1e-7", ring_of_period_0_7(1e-7, 1.0)),
        ("rational 1e-6", ring_of_period_0_7(1e-7, 1e-6)),
        ("rational 1e6", ring_of_period_0_7(1e-7, 1e6)),
    ] {
        for (box_name, u) in [
            ("straddle", Ivl::new(-0.2, 0.2)),
            ("just under a period", Ivl::new(-0.35 + 1e-12, 0.35 - 1e-12)),
            ("a period", Ivl::new(-0.35, 0.35)),
            ("just over", Ivl::new(-0.35, 0.35 + 1e-12)),
            ("twice", Ivl::new(-0.7, 0.7)),
            ("next copy across cut", Ivl::new(1.3, 1.5)),
            ("start just below copy 5's cut", Ivl::new(lo, 3.6)),
            ("end just below copy 5's cut", Ivl::new(3.4, lo)),
        ] {
            let m = copies_misses(&s, [u, v], 64);
            assert!(
                m.is_empty(),
                "{name} / {box_name}: {} misses, first {}",
                m.len(),
                m[0]
            );
        }
    }
}

/// PF2736 review: a range starting 1.8e-16 below copy 5's cut (where lo / 0.7 rounds to 5)
/// crosses that cut, and its knot lines list it; the quotient's own floor started the walk
/// at copy 5 and missed it.
#[test]
fn a_range_just_below_a_copys_cut_lists_the_cut() {
    let s = ring_of_period_0_7(1e-7, 1.0);
    let lo = 3.499_999_999_999_999_6_f64;
    let at: Vec<f64> = s
        .knot_lines(ParamAxis::U, lo, 3.6)
        .unwrap()
        .map(|l| l.at)
        .collect();
    assert_eq!(at, vec![5.0 * 0.7], "{at:?}");
    // From further below, as before.
    let at: Vec<f64> = s
        .knot_lines(ParamAxis::U, 3.3, 3.6)
        .unwrap()
        .map(|l| l.at)
        .collect();
    assert_eq!(at, vec![4.0 * 0.7 + 0.525, 5.0 * 0.7], "{at:?}");
}

/// Every bit of every partial of `j`, `a + b <= N`.
fn jet_bits<const N: usize>(j: &SurfaceJet<[Ivl; 3], N>) -> Vec<u64> {
    let mut out = Vec::new();
    for a in 0..=N {
        for b in 0..=N - a {
            for x in j.get(a, b).unwrap() {
                out.extend([x.lo.to_bits(), x.hi.to_bits()]);
            }
        }
    }
    out
}

/// `s`'s enclosures over `uv` of every form and order, each as bits (an `Err` as its debug
/// text's bytes). With `fresh`, `s`'s memo is emptied before each form, so none reads what
/// another kept (the middles or the boxes: [`Middles`]).
fn every_form(s: &NurbsSurface<3>, uv: [Ivl; 2], about: About<3>, fresh: bool) -> Vec<Vec<u64>> {
    fn of<const N: usize>(r: Result<SurfaceJet<[Ivl; 3], N>>) -> Vec<u64> {
        match r {
            Ok(j) => jet_bits(&j),
            Err(e) => format!("{e:?}").bytes().map(u64::from).collect(),
        }
    }
    let span = |axis, t: Ivl| s.knot_vector(axis).span(t.mid(), Approach::Above).unwrap();
    let sp = [span(ParamAxis::U, uv[0]), span(ParamAxis::V, uv[1])];
    let grown = uv.map(|t| Ivl::new(t.lo - 0.01, t.hi + 0.01));
    let middle = uv.map(|t| Ivl::from(t.mid()));
    let forms: [&dyn Fn() -> Vec<u64>; 10] = [
        &|| of(s.partials_over::<0>(uv, 0, about)),
        &|| of(s.partials_over::<1>(uv, 0, about)),
        &|| of(s.partials_over::<2>(uv, 0, about)),
        &|| of(s.partials_over_continued::<2>(grown, 0, about)),
        &|| of(s.partials_over_piece::<1>(sp, uv, about)),
        &|| of(s.partials_over_piece::<4>(sp, uv, about)),
        &|| {
            of(s.expansion::<1>(sp, uv, about)
                .and_then(|e| e.partials_over(uv)))
        },
        &|| {
            of(s.expansion::<2>(sp, uv, about)
                .and_then(|e| e.partials_over(uv)))
        },
        &|| {
            of(s.expansion::<2>(sp, uv, about)
                .and_then(|e| e.partials_over(middle)))
        },
        &|| {
            of(s.expansion::<2>(sp, uv, about)
                .and_then(|e| e.partials_over(grown)))
        },
    ];
    forms
        .iter()
        .map(|form| {
            if fresh {
                *s.middles().held.lock().unwrap() = Held::default();
            }
            form()
        })
        .collect()
}

/// SD361: an enclosure through the surface's memo of middles and of boxes ([`Middles`]),
/// filled or not, shared by a clone or not, is the one a surface with an empty memo makes,
/// bit for bit, for every form, order, box and point taken about; the pin's
/// `the_memo_gives_the_fresh_enclosure_bit_for_bit`, and (slice 2) a box enclosed again,
/// by the same form or another of the same order and middle, reads the jet it gave first.
#[test]
fn the_memo_of_middles_gives_the_fresh_enclosure_bit_for_bit() {
    for rational in [false, true] {
        for far in [false, true] {
            let d = data(rational, far);
            let kept = build(&d);
            let shared = kept.clone();
            let o = if far {
                [1000.5, -998.0, 1.0]
            } else {
                [0.5, 2.0, 1.0]
            };
            for round in 0..2 {
                for uv in boxes() {
                    for about in [About::Origin, About::Point(o), About::Middle] {
                        let fresh = every_form(&build(&d), uv, about, true);
                        let held = if round == 0 { &kept } else { &shared };
                        assert_eq!(
                            every_form(held, uv, about, false),
                            fresh,
                            "{uv:?} {about:?}"
                        );
                    }
                }
            }
            let held = kept.middles().held.lock().unwrap();
            assert!(!held.at.is_empty(), "the memo keeps the middles it summed");
            assert!(
                !held.boxes.is_empty(),
                "the memo keeps the enclosures it took"
            );
        }
    }
}

/// An order-zero box can use a saved table and saves the box itself. The same
/// middle at another width can ask for the table again before an expansion keeps it.
#[test]
fn a_value_box_and_an_expansion_share_the_same_middle_bits() {
    for rational in [false, true] {
        let s = build(&data(rational, false));
        let uv = [Ivl::new(0.125, 0.375), Ivl::new(0.375, 0.625)];
        let small = [Ivl::new(0.1875, 0.3125), uv[1]];
        let value = |b| {
            jet_bits(
                &s.partials_over_piece::<0>([2, 4], b, About::Middle)
                    .unwrap(),
            )
        };
        let first = value(uv);
        assert_eq!(value(uv), first);
        let second = value(small);
        {
            let held = s.middles().held.lock().unwrap();
            assert!(held.at.is_empty());
            assert_eq!(held.boxes.len(), 2);
        }
        let expansion = s.expansion::<1>([2, 4], uv, About::Middle).unwrap();
        assert_eq!(s.middles().held.lock().unwrap().at.len(), 1);
        for (b, expected) in [(uv, first), (small, second)] {
            let jet = expansion.partials_over(b).unwrap();
            assert_eq!(jet_bits(&jet).get(..6), Some(expected.as_slice()));
        }
    }
}

/// A box the form can't prove the weights positive over is refused again from the memo, with the
/// weight's enclosure it was refused with, by the piece and by an expansion, and its halves are
/// enclosed as they are on a surface asked for nothing before. The refusals stay within their cap.
#[test]
fn a_box_refused_for_its_weights_is_refused_again_from_the_memo() {
    let uneven = || {
        let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..9).map(|i| [f64::from(i / 3), f64::from(i % 3), f64::from(i % 2)]);
        let weights = [100.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 100.0];
        let points = Net::new(3, 3, points.collect()).unwrap();
        NurbsSurface::new(
            k(),
            k(),
            points,
            Some(Net::new(3, 3, weights.to_vec()).unwrap()),
        )
        .unwrap()
    };
    let (span, whole) = ([2, 2], [Ivl::new(0.0, 1.0); 2]);
    let weight = |e: NurbsSurfaceError| {
        let NurbsSurfaceError::Enclosure(EnclosureCause::WeightsNotPositive { weight }) = e else {
            panic!("{e:?}");
        };
        [weight.lo, weight.hi].map(f64::to_bits)
    };
    let s = uneven();
    let piece = |s: &NurbsSurface<3>, uv| s.partials_over_piece::<0>(span, uv, About::Middle);
    let first = weight(piece(&s, whole).unwrap_err());
    assert_eq!(s.middles().held.lock().unwrap().unproved.len(), 1);
    assert_eq!(weight(piece(&s, whole).unwrap_err()), first);
    let other = uneven();
    let expansion = other.expansion::<0>(span, whole, About::Middle).unwrap();
    for _ in 0..2 {
        assert_eq!(weight(expansion.partials_over(whole).unwrap_err()), first);
        assert_eq!(weight(piece(&other, whole).unwrap_err()), first);
        assert_eq!(other.middles().held.lock().unwrap().unproved.len(), 1);
    }
    let small = [Ivl::new(0.5, 0.5625), Ivl::new(0.5, 0.5625)];
    assert_eq!(
        jet_bits(&piece(&s, small).unwrap()),
        jet_bits(&piece(&uneven(), small).unwrap())
    );
    for k in 0..BOXES_CAP + 100 {
        let wide = [Ivl::new(0.0, 1.0 + k as f64 * 1e-9), whole[1]];
        assert!(piece(&s, wide).is_err());
    }
    let kept = s.middles().held.lock().unwrap().unproved.len();
    assert!(kept > 0 && kept <= BOXES_CAP, "{kept}");
}

/// The memo's keys hash one word a field with the small fields packed into one (row PF4169):
/// keys that differ in any one field, a packed one included, hash apart here, and equal keys
/// hash alike, so the packing loses none of a key.
#[test]
fn the_memo_keys_hash_every_field() {
    use core::hash::BuildHasher;
    let ivl = [Ivl::new(0.25, 0.5), Ivl::new(0.5, 0.75)];
    let at = [0.375, 0.625];
    let boxes = [
        BoxKey::<3>::new::<2>([2, 3], at, [false, false], ivl, About::Origin),
        BoxKey::<3>::new::<2>([2, 4], at, [false, false], ivl, About::Origin),
        BoxKey::<3>::new::<2>([2, 3], [0.375, 0.5], [false, false], ivl, About::Origin),
        BoxKey::<3>::new::<2>([2, 3], at, [true, false], ivl, About::Origin),
        BoxKey::<3>::new::<2>([2, 3], at, [false, true], ivl, About::Origin),
        BoxKey::<3>::new::<1>([2, 3], at, [false, false], ivl, About::Origin),
        BoxKey::<3>::new::<2>([2, 3], at, [false, false], ivl, About::Middle),
        BoxKey::<3>::new::<2>([2, 3], at, [false, false], ivl, About::Point([0.0; 3])),
        BoxKey::<3>::new::<2>(
            [2, 3],
            at,
            [false, false],
            ivl,
            About::Point([0.0, 1.0, 0.0]),
        ),
        BoxKey::<3>::new::<2>(
            [2, 3],
            at,
            [false, false],
            [Ivl::new(0.25, 0.5), Ivl::new(0.5, 0.875)],
            About::Origin,
        ),
    ];
    let hashes: Vec<u64> = boxes.iter().map(|k| FixedState.hash_one(k)).collect();
    for (i, a) in hashes.iter().enumerate() {
        assert_eq!(*a, FixedState.hash_one(boxes[i]), "equal keys hash alike");
        for b in &hashes[i + 1..] {
            assert_ne!(a, b, "{i}");
        }
    }
    let middle = |span: [usize; 2], orders: [usize; 2], flat: [bool; 2], weight: bool| MiddleKey {
        near: false,
        span,
        at: [1, 2],
        orders,
        flat,
        weight,
    };
    let middles = [
        middle([1, 2], [2, 3], [false, false], false),
        middle([2, 1], [2, 3], [false, false], false),
        middle([1, 2], [3, 2], [false, false], false),
        middle([1, 2], [2, 3], [true, false], false),
        middle([1, 2], [2, 3], [false, true], false),
        middle([1, 2], [2, 3], [false, false], true),
    ];
    let hashes: Vec<u64> = middles.iter().map(|k| FixedState.hash_one(k)).collect();
    for (i, a) in hashes.iter().enumerate() {
        for b in &hashes[i + 1..] {
            assert_ne!(a, b, "{i}");
        }
    }
}

/// Past [`MIDDLES_CAP`] middles, or [`BOXES_CAP`] enclosures, that half of the memo is
/// emptied and starts again: it never holds more, and what it gives is still the fresh
/// enclosure.
#[test]
fn the_memo_of_middles_stays_within_its_cap() {
    let d = data(true, false);
    let (kept, fresh) = (build(&d), build(&d));
    for k in 0..BOXES_CAP + 100 {
        let x = (k as f64 + 0.5) / (BOXES_CAP + 100) as f64;
        let uv = [Ivl::new(x * 0.4, x * 0.4 + 0.01), Ivl::new(0.3, 0.35)];
        let a = kept.partials_over::<1>(uv, 0, About::Middle).unwrap();
        let b = fresh.partials_over::<1>(uv, 0, About::Middle).unwrap();
        assert_eq!(jet_bits(&a), jet_bits(&b));
        // `fresh` is emptied each time: its memo never serves a later box.
        *fresh.middles().held.lock().unwrap() = Held::default();
    }
    let held = kept.middles().held.lock().unwrap();
    let (middles, boxes) = (held.at.len(), held.boxes.len());
    assert!(middles <= MIDDLES_CAP && middles > 0, "{middles}");
    assert!(boxes <= BOXES_CAP && boxes > 0, "{boxes}");
}

/// Row PF3429: past [`MIDDLES_CAP`] tables the kept ones become the previous generation, and
/// a table read from it is kept again, so one asked once in every generation survives any
/// number of others (the pin's emptying dropped it), and gives the bits it was kept with; one
/// never asked again is gone two generations on; neither generation holds more than the cap.
#[test]
fn a_table_asked_again_survives_the_cap() {
    let m = Middles::<3>::default();
    let key = |k: usize| MiddleKey {
        near: false,
        span: [k, 0],
        at: [0, 0],
        orders: [1, 1],
        flat: [false, false],
        weight: false,
    };
    #[allow(clippy::cast_precision_loss)]
    let table = |k: usize| [Ivl::new(k as f64, k as f64 + 0.5); 4];
    let bits = |t: &[Ivl]| {
        t.iter()
            .map(|x| [x.lo, x.hi].map(f64::to_bits))
            .collect::<Vec<_>>()
    };
    m.keep(key(0), &table(0));
    let mut hm = [IZ; 4];
    for k in 1..4 * MIDDLES_CAP {
        if k % (MIDDLES_CAP / 2) == 0 {
            assert!(m.read(&key(0), &mut hm), "asked again at {k}");
            assert_eq!(bits(&hm), bits(&table(0)));
        }
        m.keep(key(k), &table(k));
    }
    assert!(!m.read(&key(1), &mut hm), "never asked again");
    let held = m.held.lock().unwrap();
    assert!(held.at.len() <= MIDDLES_CAP && held.old_at.len() <= MIDDLES_CAP);
}

/// A net whose first span is `h = 3 2^-20` long, read up to 2,900 span lengths before it (row
/// `PF6275`): the surface is `(10 + u, 10 + v, 10 + u^2)` exactly (every control point is a
/// double, the weights turn along `v` only), its continuation too. A point's box holds the true
/// point and is a few roundings (1e-14) of the terms summed wide: about the end's entry they are
/// `h k^3`, 7e4 at `k = 2900` spans past the end, so within 1e-8. Summed about the origin they
/// are `10 k^3`, 2.4e11, and the box was up to 1e-2 wide. The mirrored
/// net holds the same past its last span.
#[test]
fn a_point_far_past_a_short_end_span_is_read_to_the_nets_rounding() {
    let third = scx_num::fmath::powi(2.0, -20);
    let h = 3.0 * third;
    let at = |u: f64, uu: f64| [10.0 + u, 10.0 + uu];
    // the blossoms of u and u^2 at the knots of each point: (a + b + c) / 3 and
    // (ab + bc + ca) / 3
    // four points hold the first span; the knot of multiplicity 3 at h starts a second piece on
    // three more, never read
    let near = [
        at(0.0, 0.0),
        at(third, 0.0),
        at(2.0 * third, h * third),
        at(h, h * h),
        at(0.25, 0.0),
        at(0.5, 0.0),
        at(1.0, 0.0),
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, h, h, h, 1.0, 1.0, 1.0, 1.0];
    for mirrored in [false, true] {
        for rational in [false, true] {
            let sign = if mirrored { -1.0 } else { 1.0 };
            let mut order: Vec<usize> = (0..near.len()).collect();
            let mut ku: Vec<f64> = knots.iter().map(|k| sign * k).collect();
            if mirrored {
                order.reverse();
                ku.reverse();
            }
            let vs = [0.0, 0.5, 1.0];
            let ws = [1.0, if rational { 0.5 } else { 1.0 }, 1.0];
            let (mut points, mut weights) = (Vec::new(), Vec::new());
            for &i in &order {
                for (v, w) in vs.iter().zip(ws) {
                    points.push([near[i][0], near[i][1], 10.0 + v]);
                    weights.push(w);
                }
            }
            let s = NurbsSurface::new(
                KnotVector::new(3, ku).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(near.len(), 3, points).unwrap(),
                rational.then(|| Net::new(near.len(), 3, weights).unwrap()),
            )
            .unwrap();
            let span = if mirrored { 6 } else { 3 };
            for k in [1.0, 60.0, 2900.0] {
                let u = -k * h;
                let j = s
                    .partials_over_piece::<1>(
                        [span, 2],
                        [Ivl::from(sign * u), Ivl::from(0.0)],
                        About::Middle,
                    )
                    .unwrap();
                let truth = [10.0 + u, 10.0 + u * u, 10.0];
                for (x, t) in j.point().iter().zip(truth) {
                    // the truth itself rounds once
                    assert!(x.lo <= t + 4e-15 && t - 4e-15 <= x.hi, "{k}: {x:?} {t}");
                    assert!(x.hi - x.lo < 1e-8, "{mirrored} {rational} {k}: {x:?}");
                }
            }
        }
    }
}

/// Past an end of the end spans of either direction or of both, on each side of the change of
/// form at one span length ([`past`]), the piece's enclosure holds the exact partials of the end
/// piece continued, the mixed one with them, over a point and over a box
/// about it (row `PF6275`).
#[test]
fn both_forms_hold_the_exact_partials_past_either_end_or_both() {
    // how far past the end, in span lengths: within, at and just past the change, and far
    //
    // The width allowed a point's box: `k` lengths out, a direction's functions of degree `p` sum
    // in size to at most `(1 + 2k)^p`, 7^2 and 7^3 here at three, 1.7e4 together, so on a net of size
    // 10 (1000 when far) one rounding of a term is up to 1.9e-11 (1.9e-9). Some ten of them make a
    // sum: 2e-10 read for the point, and up to 6.9e-10 for the partials, whose functions are
    // larger by the short spans (7.3e-8 when far). 1e-9 and 1e-7 are those widths rounded up: a
    // check that neither form cancels worse than its terms' size, not a derived bound.
    let steps = [-0.5, 0.25, 1.0, 1.0 + 2.0 * f64::EPSILON, 1.5, 3.0];
    for (rational, far, least) in [(false, false, 576), (false, true, 576), (true, false, 100)] {
        let d = data(rational, far);
        let (s, t) = (build(&d), d.exact().unwrap());
        // each direction's first and last span, with its ends
        let us = [(2, 0.0, 0.5, -1.0), (3, 0.5, 1.0, 1.0)];
        let vs = [(3, 0.0, 0.25, -1.0), (4, 0.25, 1.0, 1.0)];
        let at = |(_, a, b, way): (usize, f64, f64, f64), k: f64| {
            (if way < 0.0 { a } else { b }) + way * k * (b - a)
        };
        let mut read = 0;
        for pu in us {
            for pv in vs {
                for ku in steps {
                    for kv in steps {
                        let (u, v) = (at(pu, ku), at(pv, kv));
                        for w in [0.0, 1e-3] {
                            for about in [About::Origin, About::Middle] {
                                let uv = [Ivl::new(u - w, u + w), Ivl::new(v - w, v + w)];
                                // the weight continued may pass zero
                                let Ok(j) = s.partials_over_piece::<2>([pu.0, pv.0], uv, about)
                                else {
                                    assert!(rational);
                                    continue;
                                };
                                read += 1;
                                let side = |way: f64| {
                                    if way < 0.0 {
                                        tk::Side::Above
                                    } else {
                                        tk::Side::Below
                                    }
                                };
                                for x in [uv[0].lo, uv[0].hi] {
                                    for y in [uv[1].lo, uv[1].hi] {
                                        let want =
                                            t.derivs((x, y), (side(pu.3), side(pv.3)), 2).unwrap();
                                        for (a, b) in
                                            [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
                                        {
                                            let truth = &want.get(a, b).unwrap().exact;
                                            let g = j.get(a, b).unwrap();
                                            for e in 0..3 {
                                                assert!(
                                                    holds(g[e], &truth[e]),
                                                    "{rational} ({ku}, {kv}) ({a},{b})[{e}]: {:?} {}",
                                                    g[e],
                                                    truth[e].to_f64()
                                                );
                                                if w == 0.0 && !rational {
                                                    let size = if far { 1e-7 } else { 1e-9 };
                                                    assert!(g[e].hi - g[e].lo < size, "{:?}", g[e]);
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // two ends each way, six steps each way, two widths and two points about
        assert!(read >= least, "{rational}: {read}");
    }
}

/// The square tube of period 4 through `ring`'s corners, closed round itself in both directions
/// (a square run round a square), linear between its knots.
fn square_ring() -> NurbsSurface<3> {
    let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
    let pts = (ring.iter())
        .flat_map(|&[x, y]| ring.map(|[r, z]| [(3.0 + r) * x, (3.0 + r) * y, z]))
        .collect();
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    (NurbsSurface::new(k(), k(), Net::new(5, 5, pts).unwrap(), None).unwrap())
        .with_period(ParamAxis::U)
        .unwrap()
        .with_period(ParamAxis::V)
        .unwrap()
}

/// Row `PF9189`: a box on another copy, over a cut or over the corner of both, holds the
/// partials of each piece it meets, and no others: on a tube of flat sides, those of the sides.
#[test]
fn a_lifted_box_holds_the_pieces_of_every_copy_it_meets() {
    let s = square_ring();
    let read = |u: [f64; 2], v: [f64; 2]| {
        let uv = [Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])];
        s.partials_over_lifted::<1>(uv, About::Middle).unwrap()
    };
    let own = |u: [f64; 2], v: [f64; 2]| {
        let uv = [Ivl::new(u[0], u[1]), Ivl::new(v[0], v[1])];
        s.partials_over::<1>(uv, 0, About::Middle).unwrap()
    };
    let inside = |small: &SurfaceJet<[Ivl; 3], 1>, big: &SurfaceJet<[Ivl; 3], 1>| {
        for (i, j) in [(0, 0), (1, 0), (0, 1)] {
            for (a, b) in small.get(i, j).unwrap().iter().zip(big.get(i, j).unwrap()) {
                assert!(b.lo <= a.lo && a.hi <= b.hi, "({i}, {j}): {a:?} in {b:?}");
            }
        }
    };
    let (below, above) = ([3.75, 4.0], [0.0, 0.25]);
    for k in [-8.0, -4.0, 0.0, 4.0, 400.0] {
        let over = [3.75 + k, 4.25 + k];
        let both = read(over, over);
        for u in [below, above] {
            for v in [below, above] {
                inside(&own(u, v), &both);
            }
        }
        // on one side of the cuts, only that side's partials
        let one = read([4.125 + k, 4.25 + k], [3.5 + k, 3.75 + k]);
        let home = own([0.125, 0.25], [3.5, 3.75]);
        inside(&home, &one);
        inside(&one, &own([0.0, 0.375], [3.375, 3.875]));
    }
}

/// A net of degree 1 closed along u on the knots `[a, x, y, z, b]`.
fn closed_on([a, x, y, z, b]: [f64; 5]) -> NurbsSurface<3> {
    let u = KnotVector::new(1, vec![a, a, x, y, z, b, b]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ring = [
        [5.0, 0.0],
        [-1.0, 4.0],
        [-5.0, -3.0],
        [2.0, -6.0],
        [5.0, 0.0],
    ];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [0.0, 1.0].map(|z| [x, y, z]))
        .collect();
    let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
    net.with_period(ParamAxis::U).unwrap()
}

/// The parts a range is read at hold what `home` reads at its ends and inside, from both sides: a few periods out and far out, over the cut, and with a period
/// that does not meet the last knot.
#[test]
fn the_parts_read_hold_the_places_of_home() {
    let nets = [
        [-1.0 / 3.0, 0.1, 0.7, 1.9, 2.6],
        [1000.3, 1000.9, 1001.7, 1003.3, 1006.583185307179],
        [-2.0427810260254615, -1.5, -0.5, 0.25, 0.5076369681463155],
    ];
    let mut rng = Mix(11);
    let mut met = [0_usize; 2];
    for net in nets.map(closed_on) {
        let axis = ParamAxis::U;
        met[usize::from(net.period_meets_knots(axis))] += 1;
        let (a, b) = net.knot_vector(axis).ends();
        let p = net.period(axis).unwrap();
        for turns in [1.0, -1.0, 7.0, -94.0, 65_537.0, 1e12] {
            for _ in 0..400 {
                let lo = rng.range(a, b) + turns * p;
                let t = Ivl::new(lo, lo + rng.range(0.0, p));
                let parts = net.parts_read(axis, t).unwrap();
                let held = |x: f64| parts.iter().any(|w| w.lo <= x && x <= w.hi);
                for x in [t.lo, t.hi, rng.range(t.lo, t.hi).clamp(t.lo, t.hi)] {
                    for side in [Approach::Below, Approach::Above] {
                        let at = net.home(axis, x, side).0;
                        assert!(held(at), "{x}: {at} {parts:?}");
                    }
                }
            }
        }
    }
    assert!(met.iter().all(|&n| n > 0), "{met:?}");
}

/// A range over half a period long that ends a rounding past the cut, where its exact copy ends on
/// it, is read on both sides of the cut and not on what it leaves out between them.
#[test]
fn a_long_range_that_just_passes_the_cut_is_not_read_on_the_whole_domain() {
    let (a, b) = (-1.7143395778990655, 4.688630741349644);
    let net = closed_on([a, 0.0, 1.0, 2.0, b]);
    let axis = ParamAxis::U;
    let t = Ivl::new(-4.993509666021013, a.next_up());
    assert!(t.hi - t.lo > 0.5 * net.period(axis).unwrap());
    assert_eq!(net.own_parts(axis, t).unwrap().len(), 1);
    let parts = net.parts_read(axis, t).unwrap();
    let read: f64 = parts.iter().map(|w| w.hi - w.lo).sum();
    assert!(read - (t.hi - t.lo) < 1e-14, "{parts:?}");
    assert!(parts.iter().any(|w| w.lo == a && w.hi >= t.hi), "{parts:?}");
}

/// `1.next_down()` stands inside the copy of `[-1, 0]` that ends at 1, but rounds onto the cut: from above it
/// is read at -1, from below at 0. A range up to it is read at both, and not between them.
#[test]
fn a_range_that_rounds_onto_the_cut_is_read_at_both_ends() {
    let net = closed_on([-1.0, -0.75, -0.5, -0.375, 0.0]);
    let axis = ParamAxis::U;
    let last = 1.0_f64.next_down();
    let home = |x: f64, side| net.home(axis, x, side).0;
    assert_eq!(
        [home(last, Approach::Below), home(last, Approach::Above)],
        [0.0, -1.0]
    );
    let read = |lo: f64, hi: f64| {
        let parts = net.parts_read(axis, Ivl::new(lo, hi)).unwrap();
        parts.iter().map(|w| [w.lo, w.hi]).collect::<Vec<_>>()
    };
    for hi in [last, 1.0] {
        assert_eq!(read(0.75, hi), [[-0.25, 0.0], [-1.0, -1.0]]);
    }
    let inside = last.next_down();
    assert_eq!(read(0.75, inside), [[-0.25, inside - 1.0]]);
    assert_eq!(read(1.0, 1.25), [[-1.0, -0.75], [0.0, 0.0]]);
    let mut alone = read(1.0, 1.0);
    alone.sort_by(|v, w| v[0].total_cmp(&w[0]));
    assert_eq!(alone, [[-1.0, -1.0], [0.0, 0.0]]);
}

/// A range on the cut alone, on another copy, is read beside the cut and not on the whole domain.
#[test]
fn a_range_on_the_cut_alone_is_read_beside_it() {
    let net = closed_on([-1.0 / 3.0, 0.1, 0.7, 1.9, 2.6]);
    let axis = ParamAxis::U;
    let (a, p) = (net.knot_vector(axis).ends().0, net.period(axis).unwrap());
    for turns in (-50..50).filter(|&k| k != 0 && k != 1) {
        let cut = a + f64::from(turns) * p;
        for t in [Ivl::from(cut), Ivl::new(cut.next_down(), cut.next_up())] {
            let parts = net.parts_read(axis, t).unwrap();
            assert!(
                parts.iter().all(|w| w.hi - w.lo < 1e-12),
                "{turns}: {parts:?}"
            );
        }
    }
}

/// Row `PF9189`: knots from `-2^40` to `4h`: the period rounds, so the last knots are not a
/// period past the first, and a box off the knots has no copy it can be put on. On the knots the
/// net is read as it is, to the last of them.
#[test]
fn a_box_off_knots_the_period_does_not_reach_is_refused() {
    let (far, h) = (1_099_511_627_776.0, 1.0 / 65_536.0);
    let knots = [
        -far,
        -far,
        -far / 2.0,
        0.0,
        h,
        2.0 * h,
        3.0 * h,
        4.0 * h,
        4.0 * h,
    ];
    let rows = [
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [2.0, 1.0, 1.0],
        [2.0, 2.0, 1.0],
        [1.0, 3.0, 100.0],
        [0.0, 2.0, 1.0],
        [0.0, 0.0, 1.0],
    ];
    let pts = (rows.iter())
        .flat_map(|&[x, y, z]| [[x, y, 0.0], [x, y, z]])
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, knots.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(7, 2, pts).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    for (net, axis) in [(net.swapped(), ParamAxis::V), (net, ParamAxis::U)] {
        assert!(!net.period_meets_knots(axis));
        let read = |lo: f64, hi: f64| {
            let (along, up) = (Ivl::new(lo, hi), Ivl::from(1.0));
            let uv = match axis {
                ParamAxis::U => [along, up],
                ParamAxis::V => [up, along],
            };
            net.partials_over_lifted::<0>(uv, About::Middle)
        };
        let z = read(-far, 4.0 * h).unwrap().get(0, 0).unwrap()[2];
        assert!(z.lo <= 1.0 && z.hi >= 100.0, "{z:?}");
        let z = read(2.0 * h, 2.0 * h).unwrap().get(0, 0).unwrap()[2];
        assert!(z.lo <= 100.0 && z.hi >= 100.0, "{z:?}");
        for (lo, hi) in [(3.0 * h, 5.0 * h), (-far - 1.0, -far), (5.0 * h, 6.0 * h)] {
            assert_eq!(net.own_parts(axis, Ivl::new(lo, hi)), None);
            assert!(matches!(
                read(lo, hi),
                Err(NurbsSurfaceError::Enclosure(
                    EnclosureCause::BoxOutside { .. }
                ))
            ));
        }
    }
}

/// The partial less the travel holds the exact partial at a 7 x 7 grid of random boxes, on
/// random rational surfaces with weights within a factor `10^decades` of 1, for the travel
/// it picks and for ones far off it. The boxes proved, and those declined for their weights.
fn less_travel_against_truth(seed: u64, surfaces: usize, decades: f64) -> [usize; 2] {
    let mut rng = Mix(seed);
    let [mut proved, mut declined] = [0usize; 2];
    for _ in 0..surfaces {
        let mut d = random_surface(&mut rng);
        d.weights = Some(
            (0..d.points.len())
                .map(|_| scx_num::fmath::powf(10.0, rng.range(-decades, decades)))
                .collect(),
        );
        let s = build(&d);
        let t = stored(&s);
        let (p, q) = d.degrees;
        let spans = |k: &[f64], p: usize| -> Vec<usize> {
            (p..k.len() - p - 1).filter(|&i| k[i] < k[i + 1]).collect()
        };
        let (us, vs) = (spans(&d.knots_u, p), spans(&d.knots_v, q));
        for _ in 0..6 {
            let (ku, kv) = (us[rng.below(us.len())], vs[rng.below(vs.len())]);
            let (ua, ub) = (d.knots_u[ku], d.knots_u[ku + 1]);
            let (va, vb) = (d.knots_v[kv], d.knots_v[kv + 1]);
            let uv = [
                random_range(ua, ub, &mut rng),
                random_range(va, vb, &mut rng),
            ];
            let e = s.expansion::<1>([ku, kv], uv, About::Middle).unwrap();
            let far = core::array::from_fn(|_| rng.range(-1e3, 1e3));
            for across in AXES {
                let mut all = Vec::new();
                match (e.partials_over(uv), e.partial_less_travel(across, uv)) {
                    (Ok(_), Ok(Some(x))) => {
                        all.push(x);
                        all.push(e.less_travel(across, uv, far).unwrap());
                        proved += 1;
                    }
                    (Ok(_), Ok(None)) => {
                        assert!(e.flat[usize::from(across == ParamAxis::U)]);
                    }
                    // the same weights over the same box: declined in both but for rounding
                    (Err(_), Err(_) | Ok(None)) => declined += 1,
                    (a, b) => panic!("{uv:?}: {a:?} against {b:?}"),
                }
                let side = |x: f64, a: f64| {
                    if x == a {
                        tk::Side::Above
                    } else {
                        tk::Side::Below
                    }
                };
                for x in dense(uv[0], 7) {
                    for y in dense(uv[1], 7) {
                        if all.is_empty() {
                            continue;
                        }
                        let want = t.derivs((x, y), (side(x, ua), side(y, va)), 1).unwrap();
                        let (a, b) = if across == ParamAxis::U {
                            (1, 0)
                        } else {
                            (0, 1)
                        };
                        let want = &want.get(a, b).unwrap().exact;
                        for got in &all {
                            for (g, w) in got.iter().zip(want) {
                                assert!(
                                    holds(*g, w),
                                    "{across:?} ({x}, {y}): {g:?} {}",
                                    w.to_f64()
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    [proved, declined]
}

#[test]
fn a_partial_less_the_travel_holds_the_truth() {
    let [mild, _] = less_travel_against_truth(0x10743, 24, 0.5);
    let [steep, declined] = less_travel_against_truth(0x10744, 24, 3.0);
    assert!(
        mild > 24 && steep > 24 && declined > 0,
        "{mild} {steep} {declined}"
    );
}

/// A quarter round of radius 0.01 along a straight edge 1 long, one span: its partial across
/// is the same all along the edge, so the box's length must not widen it. The quotient's
/// own enclosure is a hundred times the radius wide.
#[test]
fn a_long_round_is_as_narrow_across_as_at_one_point() {
    let r = 0.01;
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [[r, 0.0], [r, r], [0.0, r]];
    let points = [0.0, 1.0]
        .into_iter()
        .flat_map(|z| arc.map(|[x, y]| [x, y, z]))
        .collect();
    let line = vec![0.0, 0.0, 1.0, 1.0];
    let turn = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let s = build(&SurfaceData {
        degrees: (1, 2),
        knots_u: line,
        knots_v: turn,
        points,
        weights: Some([1.0, h, 1.0, 1.0, h, 1.0].to_vec()),
    });
    let width = |d: [Ivl; 3]| d.iter().fold(0.0f64, |m, x| m.max(x.hi - x.lo));
    let band = Ivl::new(0.0, 0.25);
    let across = |u: Ivl| {
        let e = s.expansion::<1>([1, 2], [u, band], About::Middle).unwrap();
        let whole = e.partials_over([u, band]).unwrap().get(0, 1).unwrap();
        let less = e.partial_less_travel(ParamAxis::V, [u, band]).unwrap();
        (width(whole), less.map(width))
    };
    let (point, none) = across(Ivl::from(0.5));
    assert!(none.is_none(), "{none:?}");
    let (whole, less) = across(Ivl::new(0.0, 1.0));
    let less = less.unwrap();
    assert!(less <= point * (1.0 + 1e-9), "{less} against {point}");
    assert!(whole > 20.0 * less, "{whole} against {less}");
    // on the rim, one point wide across
    let rim = [Ivl::new(0.0, 1.0), Ivl::from(1.0)];
    let e = s.expansion::<1>([1, 2], rim, About::Middle).unwrap();
    let whole = width(e.partials_over(rim).unwrap().get(0, 1).unwrap());
    let less = width(e.partial_less_travel(ParamAxis::V, rim).unwrap().unwrap());
    assert!(
        whole > 0.1 && less < 1e-9,
        "on the rim {whole} against {less}"
    );
}

#[test]
fn a_polynomial_net_has_no_travel_to_take_out() {
    let s = build(&data(false, false));
    let uv = [Ivl::new(0.0, 0.5), Ivl::new(0.0, 0.25)];
    let e = s.expansion::<1>([2, 3], uv, About::Middle).unwrap();
    for across in AXES {
        assert_eq!(e.partial_less_travel(across, uv).unwrap(), None);
    }
}

/// `S = (2 u / (1 + u), v, 0)`. An expansion of order 0 one point wide across holds no first
/// partial there, so it has none to give; one of order 1 holds the truth, 1 along `v` and 8/9
/// along `u` at `u = 1/2`.
#[test]
fn an_order_zero_expansion_has_no_partial_across() {
    let ends = vec![0.0, 0.0, 1.0, 1.0];
    let s = build(&SurfaceData {
        degrees: (1, 1),
        knots_u: ends.clone(),
        knots_v: ends,
        points: vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
        weights: Some(vec![1.0, 1.0, 2.0, 2.0]),
    });
    let (all, half) = (Ivl::new(0.0, 1.0), Ivl::from(0.5));
    for (across, uv, entry, want) in [
        (ParamAxis::V, [all, half], 1, 1.0),
        (ParamAxis::U, [half, all], 0, 8.0 / 9.0),
    ] {
        let e = s.expansion::<0>([1, 1], uv, About::Middle).unwrap();
        assert_eq!(e.partial_less_travel(across, uv).unwrap(), None);
        let e = s.expansion::<1>([1, 1], uv, About::Middle).unwrap();
        let got = e.partial_less_travel(across, uv).unwrap().unwrap()[entry];
        assert!(got.lo <= want && want <= got.hi, "{across:?}: {got:?}");
    }
}

/// Issue #1855: where the weight is not proved positive over some box of a surface, later boxes
/// sum it before the points, and a box refused once is refused from the memo. Every form, order,
/// box and point taken about gives the bits and the errors of a surface that knows of no such box:
/// with the refusal kept by the same form or by another, and for boxes that halve one.
#[test]
fn a_weight_summed_first_gives_the_same_enclosures_and_errors() {
    for far in [false, true] {
        let d = {
            let mut d = data(true, far);
            // weights a hundredfold apart, in no order
            for (k, w) in d.weights.iter_mut().flatten().enumerate() {
                *w = [1.0, 0.03, 0.4, 3.0, 0.08][k * k % 5];
            }
            d
        };
        let kept = build(&d);
        let (mut refused, mut proved) = (0, 0);
        let whole_spans = [(0.0, 0.5), (0.5, 1.0)].into_iter().flat_map(|(a, b)| {
            [(0.0, 0.25), (0.25, 1.0)].map(|(c, d)| [Ivl::new(a, b), Ivl::new(c, d)])
        });
        for uv in boxes().into_iter().chain(whole_spans) {
            let halves = [
                Ivl::new(uv[0].lo, uv[0].mid()),
                Ivl::new(uv[0].mid(), uv[0].hi),
            ];
            for uv in [uv, [halves[0], uv[1]], [halves[1], uv[1]]] {
                for about in [About::Origin, About::Point([0.5, 2.0, 1.0]), About::Middle] {
                    let fresh = every_form(&build(&d), uv, about, true);
                    for _ in 0..2 {
                        assert_eq!(
                            every_form(&kept, uv, about, false),
                            fresh,
                            "{uv:?} {about:?}"
                        );
                    }
                    let span = |axis, t: Ivl| kept.knot_vector(axis).span(t.mid(), Approach::Above);
                    let sp = [
                        span(ParamAxis::U, uv[0]).unwrap(),
                        span(ParamAxis::V, uv[1]).unwrap(),
                    ];
                    // an expansion for its own box: its error at once, or the same partials
                    let apart = build(&d)
                        .expansion::<1>(sp, uv, about)
                        .and_then(|e| e.partials_over(uv));
                    let over = kept
                        .expansion_over::<1>(sp, uv, about)
                        .and_then(|e| e.partials_over(uv));
                    assert_eq!(
                        over.as_ref().map(jet_bits).map_err(|e| format!("{e:?}")),
                        apart.as_ref().map(jet_bits).map_err(|e| format!("{e:?}")),
                        "{uv:?} {about:?}"
                    );
                    *if apart.is_err() {
                        &mut refused
                    } else {
                        &mut proved
                    } += 1;
                }
            }
        }
        assert!(refused > 10 && proved > 10, "{refused} refused, {proved}");
        assert!(!kept.middles().held.lock().unwrap().unproved.is_empty());
    }
}

/// The refusals kept stay within [`BOXES_CAP`], and a surface whose weights are always proved
/// keeps none, so it never sums its weight apart.
#[test]
fn refused_boxes_stay_within_the_cap() {
    let m = Middles::<3>::default();
    let uv = [Ivl::new(0.0, 1.0); 2];
    let refused = Err(unproved(Ivl::new(-1.0, 1.0)));
    for k in 0..BOXES_CAP + 10 {
        let key = BoxKey::new::<1>([k, 0], [0.5; 2], [false; 2], uv, About::Middle);
        m.keep_answer::<1>(key, &refused);
        assert!(matches!(m.unproved::<2>(&key), Kept::Unproved(_)));
    }
    let kept = m.held.lock().unwrap().unproved.len();
    assert!(kept <= BOXES_CAP && kept > 0, "{kept}");
    let s = build(&data(true, false));
    let uv = [Ivl::new(0.1, 0.2), Ivl::new(0.3, 0.4)];
    for _ in 0..2 {
        s.partials_over::<2>(uv, 0, About::Middle).unwrap();
    }
    let key = BoxKey::new::<1>([2, 4], uv.map(Ivl::mid), [false; 2], uv, About::Middle);
    assert!(matches!(
        s.middles().unproved::<1>(&key),
        Kept::Not { screen: false }
    ));
}
