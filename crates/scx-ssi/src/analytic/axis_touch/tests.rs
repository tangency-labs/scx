// Written for solidcorex. Apache-2.0.
//! A bend's two sides past its axis (PF2641): the arch `(0, 0), (8, 12), (22, 12), (30, 0)`
//! in the plane `z = 20`, cut at its apex `(15, 9)` by the axis through `(15, 0, 20)` along
//! `y`, each half turned a quarter about it, the near half up and the far half down. The two
//! walls stand in half-planes a quarter turn apart either way and share only the apex, the
//! pole of both: exactly one tangent point there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::vector2d::Point2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Definition, Procedural};

use super::*;

type P = [f64; 3];

fn lerp(a: P, b: P, t: f64) -> P {
    [0, 1, 2].map(|i| a[i] + (b[i] - a[i]) * t)
}

/// The arch's cubic over `[t0, t1]` in the plane `z = 20`, by de Casteljau (exact at these
/// dyadic splits).
fn arch(t0: f64, t1: f64) -> NurbsCurve<3> {
    let whole = [
        [0.0, 0.0, 20.0],
        [8.0, 12.0, 20.0],
        [22.0, 12.0, 20.0],
        [30.0, 0.0, 20.0],
    ];
    let split = |c: [P; 4], t: f64| {
        let [a, b, d, e] = c;
        let (ab, bd, de) = (lerp(a, b, t), lerp(b, d, t), lerp(d, e, t));
        let (abd, bde) = (lerp(ab, bd, t), lerp(bd, de, t));
        let m = lerp(abd, bde, t);
        ([a, ab, abd, m], [m, bde, de, e])
    };
    let (_, rest) = split(whole, t0);
    let (piece, _) = split(rest, (t1 - t0) / (1.0 - t0));
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        piece.to_vec(),
        None,
    )
    .unwrap()
}

/// `g` turned about the line through `(15, 0, 20)` along `axis`, over the `angles` (radians
/// from `g`) and its whole range.
fn turned(g: NurbsCurve<3>, axis: Vec3, angles: [f64; 2]) -> (Surface, Extent2d) {
    let r = Revolution::new(
        &Curve::Nurbs(Arc::new(g)),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(15.0, 0.0, 20.0),
        axis,
    )
    .unwrap();
    let s = Surface::Procedural(Arc::new(
        Procedural::new(Definition::Revolution(r)).unwrap(),
    ));
    let [u0, u1] = angles.map(|t| turning(&s).unwrap().parameter(t));
    (s, Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap())
}

const TOL: f64 = 1e-5;

#[test]
fn the_two_sides_of_a_bend_past_its_axis_touch_only_at_the_apex() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    // The far half the other way: a quarter right-handed about `y`, or the same quarter
    // about `-y` read from its end.
    for (axis, u) in [
        (Vec3::Y, [0.0, FRAC_PI_2]),
        (Vec3::Y * -1.0, [1.5 * PI, TAU]),
    ] {
        let (far, fe) = turned(arch(0.5, 1.0), axis, u);
        for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
            let Some(Intersection::Pieces { curves, points }) = at_poles(x, xe, y, ye, TOL) else {
                panic!("not solved")
            };
            assert!(curves.is_empty(), "{curves:?}");
            assert_eq!(points.len(), 1, "{points:?}");
            assert!(points[0].point.distance(Point3::new(15.0, 9.0, 20.0)) <= 1e-12);
            assert_eq!(points[0].contact, Contact::Tangent);
        }
    }
}

#[test]
fn a_far_side_that_keeps_off_the_axis_is_apart() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.75, 1.0), Vec3::Y, [0.0, FRAC_PI_2]);
    assert_eq!(
        at_poles(&near, &ne, &far, &fe, TOL),
        Some(Intersection::Empty)
    );
}

/// Walls on one another (the arch is symmetric about the axis, so its two halves are one
/// meridian curve) where the turns overlap round the axis: not taken (the pairs along the
/// shared stretch pass [`MOST_PAIRS`]).
#[test]
fn walls_on_one_another_where_the_turns_overlap_are_not_taken() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.5, 1.0), Vec3::Y, [0.0, 3.5]);
    assert_eq!(at_poles(&near, &ne, &far, &fe, TOL), None);
}

#[test]
fn revolutions_on_two_axes_are_not_taken() {
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(arch(0.5, 1.0), Vec3::new(0.0, 1.0, 1e-3), [0.0, FRAC_PI_2]);
    assert_eq!(at_poles(&near, &ne, &far, &fe, TOL), None);
}

/// `g` moved by `d`.
fn moved(g: &NurbsCurve<3>, d: [f64; 3]) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(3, g.knots().to_vec()).unwrap(),
        g.points()
            .iter()
            .map(|p| [0, 1, 2].map(|i| p[i] + d[i]))
            .collect(),
        None,
    )
    .unwrap()
}

#[test]
fn sides_reaching_the_axis_at_two_heights_are_apart() {
    // The far half moved 1 along the axis: both poles on the axis, a unit apart.
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(
        moved(&arch(0.5, 1.0), [0.0, 1.0, 0.0]),
        Vec3::Y,
        [0.0, FRAC_PI_2],
    );
    for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
        assert_eq!(at_poles(x, xe, y, ye, TOL), Some(Intersection::Empty));
    }
}

#[test]
fn a_side_that_comes_within_reach_of_the_axis_without_a_pole_is_not_taken() {
    // The far half moved half the tolerance off the axis at the apex's height: within `r0` of
    // the near pole, but no pole of its own, so no touch is claimed.
    let (near, ne) = turned(arch(0.0, 0.5), Vec3::Y, [0.0, FRAC_PI_2]);
    let (far, fe) = turned(
        moved(&arch(0.5, 1.0), [0.5 * TOL, 0.0, 0.0]),
        Vec3::Y,
        [0.0, FRAC_PI_2],
    );
    assert_eq!(at_poles(&near, &ne, &far, &fe, TOL), None);
}

/// A lens about the axis through `(15, 0, 20)` along `y` in the plane `z = 20`: a cubic from
/// the pole `(15, 0)` to the pole `(15, 9)` bulging to `15 + bulge` (each pole on the axis).
fn lens(bulge: f64) -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [15.0, 0.0, 20.0],
            [15.0 + bulge, 3.0, 20.0],
            [15.0 + bulge, 6.0, 20.0],
            [15.0, 9.0, 20.0],
        ],
        None,
    )
    .unwrap()
}

/// PF3544: a circle across a bend's axis sweeps a spindle; the near side's wall and the far
/// side's (the lens past the axis) meet only at the two poles, whether the turns are apart
/// round the axis or overlap there (the far wall inside the near one: its bulge half the
/// near one's at every height). (A crossing so shallow that the walls stay within the
/// tolerance of the axis along a stretch of it is a band, not a touch: not taken.)
#[test]
fn the_two_walls_of_a_lens_across_the_axis_touch_only_at_its_two_poles() {
    let poles = [Point3::new(15.0, 0.0, 20.0), Point3::new(15.0, 9.0, 20.0)];
    for bulge in [10.0, 1.0] {
        let (near, ne) = turned(lens(-bulge), Vec3::Y, [0.0, FRAC_PI_2]);
        for u in [[0.0, FRAC_PI_2], [0.0, 3.5], [FRAC_PI_2, PI]] {
            let (far, fe) = turned(lens(0.5 * bulge), Vec3::Y, u);
            for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
                let Some(Intersection::Pieces { curves, points }) = at_poles(x, xe, y, ye, TOL)
                else {
                    panic!("not solved: bulge {bulge}, far over {u:?}")
                };
                assert!(curves.is_empty(), "{curves:?}");
                assert_eq!(points.len(), 2, "bulge {bulge}, far over {u:?}: {points:?}");
                for p in &points {
                    assert!(poles.iter().any(|q| p.point.distance(*q) <= 1e-12), "{p:?}");
                    assert_eq!(p.contact, Contact::Tangent);
                }
            }
        }
    }
}

/// Two lenses whose meridians cross off the axis (the far one bulging past the near one
/// where the turns overlap) meet along a circle: not taken.
#[test]
fn lenses_crossing_off_the_axis_are_not_taken() {
    let (near, ne) = turned(lens(-1.0), Vec3::Y, [0.0, FRAC_PI_2]);
    let far = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [15.0, 0.0, 20.0],
            [17.0, 3.0, 20.0],
            [15.2, 6.0, 20.0],
            [15.0, 9.0, 20.0],
        ],
        None,
    )
    .unwrap();
    let (far, fe) = turned(far, Vec3::Y, [0.0, 3.5]);
    assert_eq!(at_poles(&near, &ne, &far, &fe, TOL), None);
}

/// PF3544 review: a far meridian with a kink inside the pole band (out past the near one
/// within a few tolerances of the pole, then back in) crosses the near wall there, where the
/// turns overlap: a meeting off the pole that the band alone would read as the pole's touch.
/// The pairs parted in the band stand in the other order from the walls' elsewhere: not taken.
#[test]
fn a_meridian_crossing_the_other_inside_the_pole_band_is_not_taken() {
    let (near, ne) = turned(lens(-1.0), Vec3::Y, [0.0, FRAC_PI_2]);
    for t in [1e-5, 1.2e-5] {
        let far = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap(),
            vec![
                [15.0, 0.0, 20.0],
                [15.0 + 6.0 * t, 2.0 * t, 20.0],
                [15.0 + 0.5 * t, 5.0 * t, 20.0],
                [15.5, 4.5, 20.0],
                [15.0, 9.0, 20.0],
            ],
            None,
        )
        .unwrap();
        let (far, fe) = turned(far, Vec3::Y, [0.0, 3.5]);
        for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
            assert_eq!(at_poles(x, xe, y, ye, TOL), None, "kink {t:e}");
        }
    }
}

/// `g` in the plane `z = 20` turned by `angle` about the axis through `(15, 0, 20)` along `y`.
fn spun(g: &NurbsCurve<3>, angle: f64) -> NurbsCurve<3> {
    let (s, c) = fmath::sin_cos(angle);
    NurbsCurve::new(
        KnotVector::new(g.degree(), g.knots().to_vec()).unwrap(),
        g.points()
            .iter()
            .map(|&[x, y, _]| [15.0 + (x - 15.0) * c, y, 20.0 - (x - 15.0) * s])
            .collect(),
        None,
    )
    .unwrap()
}

/// PF8441: two whole lenses on one axis, one slid along it, cross in a circle wherever each
/// starts its turn: never answered as apart round the axis. (The arcs of the faces' `u`, 0 to 1,
/// read as radians, stood apart from a turn of 1 radian on.)
#[test]
fn whole_turns_on_one_axis_are_never_apart_round_it() {
    let (near, ne) = turned(lens(3.0), Vec3::Y, [0.0, TAU]);
    for by in [2.5, 6.0] {
        for deg in [
            0.0_f64, 30.0, 57.0, 58.0, 90.0, 137.0, 180.0, 223.0, 270.0, 345.0,
        ] {
            for axis in [Vec3::Y, Vec3::Y * -1.0] {
                let g = moved(&spun(&lens(3.0), deg.to_radians()), [0.0, by, 0.0]);
                let (far, fe) = turned(g, axis, [0.0, TAU]);
                for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]]
                {
                    let got = at_poles(x, xe, y, ye, TOL);
                    assert_eq!(got, None, "slid {by}, turned {deg}, about {axis:?}");
                }
            }
        }
    }
}

/// PF8441: the same of parts of a turn. Two of three quarters each always share an angle; two of
/// a quarter are apart round the axis where the second starts past the first's end and ends
/// before its start.
#[test]
fn parts_of_a_turn_are_apart_round_the_axis_only_where_their_angles_are() {
    for (turn, starts, apart) in [
        (1.5 * PI, &[0.0, 60.0, 90.0, 180.0, 300.0][..], false),
        (FRAC_PI_2, &[0.0, 60.0, 80.0, 280.0, 300.0][..], false),
        (FRAC_PI_2, &[100.0, 180.0, 260.0][..], true),
    ] {
        let (near, ne) = turned(lens(3.0), Vec3::Y, [0.0, turn]);
        for &deg in starts {
            let g = moved(&spun(&lens(3.0), f64::to_radians(deg)), [0.0, 2.5, 0.0]);
            let (far, fe) = turned(g, Vec3::Y, [0.0, turn]);
            let want = apart.then_some(Intersection::Empty);
            for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
                let got = at_poles(x, xe, y, ye, TOL);
                assert_eq!(got, want, "turns of {turn} started {deg} degrees apart");
            }
        }
    }
}

/// Review 1266V: a face written many whole turns on covers the angles it covers in the base turn.
/// Two lenses' middles, one 2.25 up the axis, cross where the first's last 5e-7 of a turn is the
/// second's first: the pair is declined there with the second in the base turn and 2^35 turns on,
/// where the rounding of its angles was a gap of 3e-6 between them.
#[test]
fn a_face_many_turns_on_covers_the_same_angles() {
    let whole = [0.0, TAU];
    let (near, _) = turned(lens(12.0), Vec3::Y, whole);
    let (far, _) = turned(moved(&lens(12.0), [0.0, 2.25, 0.0]), Vec3::Y, whole);
    let over = |u0: f64, u1: f64| Extent2d::from_bounds(u0, 0.25, u1, 0.75).unwrap();
    for n in [0.0, 1.0, -1.0, 34_359_738_452.0, -34_359_738_452.0] {
        for (ue, want) in [
            // sharing 5e-7 of a turn at the first's end, and at its start
            ([0.0, 0.250_000_5], None),
            ([0.499_999_5, 0.75], None),
            // across the seam, on to the second's start
            ([0.75, 1.250_000_5], None),
            // well apart
            ([0.6, 1.1], Some(Intersection::Empty)),
        ] {
            let (ne, fe) = (over(ue[0], ue[1]), over(n + 0.25, n + 0.5));
            for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
                let got = at_poles(x, xe, y, ye, TOL);
                assert_eq!(got, want, "first over {ue:?}, second {n} turns on");
            }
        }
    }
}

/// Review 1268A: from 2^50 turns on a point of the surface stands at another angle than its
/// parameter's, the middle of its quarter turn rounded. The two lenses' middles then share a
/// point where their parameters' angles are a sixteenth of a turn apart: the pair is declined.
/// At half as many turns the angles hold, and the two are apart.
#[test]
fn a_face_too_many_turns_on_is_not_told_apart() {
    let whole = [0.0, TAU];
    let (near, _) = turned(lens(12.0), Vec3::Y, whole);
    let (far, _) = turned(moved(&lens(12.0), [0.0, 2.25, 0.0]), Vec3::Y, whole);
    let over = |u0: f64, u1: f64| Extent2d::from_bounds(u0, 0.25, u1, 0.75).unwrap();
    let ne = over(0.125, 0.1875);
    let most = 1_125_899_906_842_624.0;
    let shared = near.point(Point2::new(0.153_317_614_957_623_25, 0.625));
    let gap = shared.distance(far.point(Point2::new(most + 0.25, 0.375)));
    assert!(gap <= TOL, "{gap}");
    for (n, want) in [
        (most, None),
        (-most - 1.0, None),
        // its ends a quarter and a half turn inside the limit
        (-most, Some(Intersection::Empty)),
        (0.5 * most, Some(Intersection::Empty)),
        (-0.5 * most, Some(Intersection::Empty)),
    ] {
        let fe = over(n + 0.25, n + 0.5);
        for [(x, xe), (y, ye)] in [[(&near, &ne), (&far, &fe)], [(&far, &fe), (&near, &ne)]] {
            assert_eq!(at_poles(x, xe, y, ye, TOL), want, "second {n} turns on");
        }
    }
}

/// A face of no height has no part of the generator, and one past its ends none either: no side is read.
/// One over a part has that part alone, its box no higher than it.
#[test]
fn a_side_has_the_generator_over_the_faces_height_and_no_more() {
    let (o, axis) = (Point3::new(15.0, 0.0, 20.0), Vec3::Y);
    let read = |v: [f64; 2]| {
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let arch = Curve::Nurbs(Arc::new(arch(0.0, 0.5)));
        let r = Revolution::new(&arch, whole, o, axis).unwrap();
        let over = Extent2d::from_bounds(0.0, v[0], 1.0, v[1]).unwrap();
        side(r, &over, axis, o, 1e-9, 1.0)
    };
    for none in [[0.0, 0.0], [0.5, 0.5], [1.0, 1.0], [1.5, 2.0]] {
        assert!(read(none).is_none(), "{none:?}");
    }
    for some in [[0.0, 1.0], [0.5, 0.75], [0.5, 2.0]] {
        assert!(read(some).is_some(), "{some:?}");
    }
}
