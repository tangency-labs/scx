// Written for solidcorex. Apache-2.0.
//! A curve that meets a surface on a side of the extent no plane has one way in from (row
//! PF9104): a hyperboloid's angle about its axis, a torus's tube angle, a horn torus's pole. The
//! truth is by construction: each hit is placed at a known angle, and the side that far past it.
//! - on the side but for the rounding of the point's place, it is a hit there;
//! - farther past than that rounding there is none, within the tolerance or not;
//! - a hit given is within the tolerance of the patch, by its whole distance;
//! - where the point is not known well enough to tell, the answer is `Undecided`, never "none".
#![allow(clippy::unwrap_used, clippy::panic)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, TAU};
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    Contact, CurveSurfaceHit, Generator, Procedural, Revolution, Surface, SurfaceError, Torus,
    intersect_curve,
};

const TOL: f64 = 1e-5;

/// A turn's parameter at an angle: the chart is rational, so no parameter is an angle's share.
fn turn_at(angle: f64) -> f64 {
    Arcs::turn(1.0).parameter(angle)
}

fn ask(
    (c, ce): &(Curve, Extent1d),
    s: &Surface,
    [u0, v0, u1, v1]: [f64; 4],
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let se = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect_curve(c, ce, s, &se, res, &mut Budget::unlimited(), &Stop::new())
}

fn line(origin: Point3, direction: Vec3, over: [f64; 2]) -> (Curve, Extent1d) {
    let ce = Extent1d::new(over[0], over[1]).unwrap();
    (Curve::Line(Line::new(origin, direction).unwrap()), ce)
}

/// The curve as a spline over its extent.
fn spline((c, ce): &(Curve, Extent1d)) -> (Curve, Extent1d) {
    let n = c.nurbs_over(*ce).unwrap();
    let over = n.domain();
    (Curve::Nurbs(Arc::new(n)), over)
}

/// The two boxes that end at `side`, above it and below it.
fn beside(side: f64) -> [[f64; 2]; 2] {
    [[side, side + 0.1], [side - 0.1, side]]
}

fn upright(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::Z, Vec3::X).unwrap()
}

fn leaning(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::new(1.0, 2.0, -0.5), Vec3::new(0.3, 0.1, 1.0)).unwrap()
}

fn tube(f: Frame) -> Surface {
    let mm = Length::from_mm;
    Torus::new(f, mm(10.0), mm(1.0), Sense::Forward)
        .unwrap()
        .into()
}

/// The line `y = z, x = 2` of the frame turned about its `z`.
fn waisted(f: &Frame) -> Surface {
    let line = Generator::Line {
        origin: f.origin() + *f.x() * 2.0,
        direction: *f.y() + *f.z(),
    };
    let along = Extent1d::new(-1.0, 3.0).unwrap();
    let turned = Revolution::from_generator(&line, along, f.origin(), f.z()).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(turned).unwrap()))
}

/// A line out from the axis crosses the waisted wall at height 1, where the generator stands at
/// `(2, 1)`: on the angle the wall's box ends at, a rounding past it, inside, and past it.
#[test]
fn a_crossing_on_a_hyperboloids_angle_side_is_on_it() {
    let far = fmath::powi(2.0, 20);
    let at = fmath::atan2(0.8, 0.6) - fmath::atan2(1.0, 2.0);
    let radius = 5.0_f64.sqrt();
    for (f, slack) in [
        (upright(Point3::ORIGIN), 1e-14),
        (leaning(Point3::new(3.0, -1.0, 2.0)), 1e-13),
        (leaning(Point3::new(far, -far, far)), 1e-9),
    ] {
        let wall = waisted(&f);
        let out = *f.x() * 0.6 + *f.y() * 0.8;
        let across = line(f.origin() + *f.z() * 1.0, out, [0.5, 6.0]);
        for c in [&across, &spline(&across)] {
            for (past, met) in [
                (-1e-3, true),
                (-slack, true),
                (0.0, true),
                (slack, true),
                (1e-6, false),
                (1e-3, false),
            ] {
                for (k, way) in [1.0, -1.0].into_iter().enumerate() {
                    let [lo, hi] = beside(turn_at(at + way * past / radius))[k];
                    let what = format!("{past} past, box {k}, {f:?}");
                    let hits = ask(c, &wall, [lo, -1.0, hi, 3.0]).unwrap();
                    match hits.as_slice() {
                        [] => assert!(!met, "{what}: no hit"),
                        [
                            CurveSurfaceHit::Point {
                                uv, point, contact, ..
                            },
                        ] => {
                            assert!(met, "{what}: a hit at {uv:?}");
                            assert_eq!(*contact, Contact::Crossing, "{what}");
                            assert!((lo..=hi).contains(&uv.x), "{what}: {uv:?}");
                            assert!(wall.point(*uv).distance(*point) <= TOL, "{what}");
                        }
                        more => panic!("{what}: {more:?}"),
                    }
                }
            }
        }
    }
}

/// A ruling of the waisted wall along the side its box ends at lies on it whole, however the last
/// bit of its angle falls; one a micrometre past the side lies outside.
#[test]
fn a_ruling_along_a_hyperboloids_angle_side_lies_on_it_whole() {
    for f in [
        upright(Point3::ORIGIN),
        leaning(Point3::new(3.0, -1.0, 2.0)),
    ] {
        let wall = waisted(&f);
        for degrees in [0.0, 17.0, 45.0, 90.0, 133.0, 271.0_f64] {
            let angle = degrees.to_radians();
            let (sin, cos) = (fmath::sin(angle), fmath::cos(angle));
            let ruling = line(
                f.origin() + (*f.x() * cos + *f.y() * sin) * 2.0,
                *f.y() * cos - *f.x() * sin + *f.z(),
                [-0.5, 2.5],
            );
            for (past, on) in [(0.0, true), (-1e-6, true), (1e-6, false)] {
                for (k, way) in [1.0, -1.0].into_iter().enumerate() {
                    let [lo, hi] = beside(turn_at(angle + way * past / 2.0))[k];
                    let what = format!("{degrees} degrees, {past} past, box {k}");
                    let se = [lo, -1.0, hi, 3.0];
                    let hits = [&ruling, &spline(&ruling)].map(|c| ask(c, &wall, se).unwrap());
                    assert_eq!(hits[0].len(), hits[1].len(), "{what}: {hits:?}");
                    for hits in &hits {
                        match hits.as_slice() {
                            [] => assert!(!on, "{what}: none"),
                            [CurveSurfaceHit::Overlap { t }] => {
                                assert!(on, "{what}: {t:?}");
                                assert!((t.length() - 3.0).abs() < 1e-9, "{what}: {t:?}");
                            }
                            more => panic!("{what}: {more:?}"),
                        }
                    }
                }
            }
        }
    }
}

/// The axis of a horn torus touches it at its pole, where every azimuth meets, on the side both
/// halves of the tube end at.
#[test]
fn a_horn_toruss_axis_touches_both_halves_of_its_tube_at_the_pole() {
    let horn = |f: Frame| -> Surface {
        Torus::horn(f, Length::from_mm(1.0), Sense::Forward)
            .unwrap()
            .into()
    };
    for f in [
        upright(Point3::ORIGIN),
        leaning(Point3::new(3.0, -1.0, 2.0)),
    ] {
        let s = horn(f);
        for (from, along) in [(6.0, -13.0), (1.0, -3.0), (2.0, -4.0)] {
            let axis = line(f.origin() + *f.z() * from, *f.z() * along, [0.0, 1.0]);
            for (lo, hi) in [(0.25, 0.5), (0.5, 0.75)] {
                for ulps in [-8.0, 0.0, 8.0] {
                    let moved = ulps * f64::EPSILON;
                    let what = format!("{lo} to {hi}, {ulps} ulps, from {from}");
                    let hits = ask(&axis, &s, [0.375, lo + moved, 0.625, hi + moved]).unwrap();
                    let [CurveSurfaceHit::Point { point, contact, .. }] = hits.as_slice() else {
                        panic!("{what}: {hits:?}");
                    };
                    assert_eq!(*contact, Contact::Tangent, "{what}");
                    assert!(point.distance(f.origin()) < 1e-12, "{what}: {point:?}");
                }
            }
        }
    }
}

/// A line stated from `2^28` off is not placed at the tube to better than some `1e-6`: that hides
/// whether it meets the tube just before a side or just past it. On the side by its numbers, or
/// less than that place's error past it, it is not "none": the point is within the tolerance of
/// the face, or that is undecided. Clear of the side both ways it is told.
#[test]
fn a_line_stated_from_far_off_is_not_told_from_the_side() {
    let away = fmath::powi(2.0, 28);
    let s = tube(Frame::WORLD);
    let across = line(
        Point3::new(10.0 - away, 0.0, -away),
        Vec3::new(1.0, 0.0, 1.0),
        [away + 0.5, away + 1.5],
    );
    let on = |past: f64| {
        let side = turn_at(FRAC_PI_4 + past);
        ask(&across, &s, [-0.1, side, 0.1, side + 0.1])
    };
    assert_eq!(on(-0.01).unwrap().len(), 1);
    assert!(on(0.01).unwrap().is_empty());
    for past in [-1e-9, 0.0, 1e-9, 3e-8, 5e-6] {
        match on(past) {
            Ok(hits) => assert_eq!(hits.len(), 1, "{past} past: none"),
            Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
        }
    }
}

/// A hit is itself off the surface by up to the tolerance, so on a side it is measured by its
/// whole distance from the patch, not by its way past the side alone. A line up the tube's outer
/// equator ends `2^-19` short of it, the side. `9.9e-6` out, the end is `1.0082e-5` from the face:
/// never a hit. `4e-6` out it is within the tolerance: a hit where the lift hides the way past.
#[test]
fn a_hit_off_a_tubes_side_is_measured_by_its_whole_distance() {
    let s = tube(Frame::WORLD);
    let two = |n: i32| fmath::powi(2.0, n);
    let short = two(-19);
    for away in [0.0, two(27), two(28), two(29)] {
        for (out, past) in [
            (9.9e-6, short),
            (4e-6, short),
            (9.9e-6, -short),
            (4e-6, -short),
        ] {
            let what = format!("{away} away, {out} out, {past} past");
            let origin = Point3::new(11.0 + out, 0.0, -away);
            let up = line(origin, Vec3::Z, [away - 0.125, away - past]);
            match ask(&up, &s, [-0.1, 0.0, 0.1, 0.1]) {
                Ok(hits) => {
                    if past < 0.0 {
                        assert_eq!(hits.len(), 1, "{what}");
                    } else if away == 0.0 {
                        assert!(hits.is_empty(), "{what}: {hits:?}");
                    }
                    for h in &hits {
                        let CurveSurfaceHit::Point { uv, point, .. } = h else {
                            panic!("{what}: {h:?}");
                        };
                        assert!(uv.y >= 0.0, "{what}: {uv:?}");
                        assert!(s.point(*uv).distance(*point) <= TOL, "{what}: {point:?}");
                    }
                }
                Err(SurfaceError::Undecided { .. }) => assert!(away > 0.0 && past > 0.0, "{what}"),
                Err(e) => panic!("{what}: {e:?}"),
            }
        }
    }
}

/// Far off, a torus and a line across it are placed no nearer than the model's own numbers round:
/// a crossing `1e-10` past the side cannot be told from one on it, one a hundredth past it can. A
/// hit given is within the tolerance of the face.
#[test]
fn a_crossing_on_a_far_tubes_side_is_told_to_the_models_rounding() {
    let far = fmath::powi(2.0, 30);
    for away in [0.0, far] {
        let s = tube(upright(Point3::new(0.0, away, 0.0)));
        let across = line(
            Point3::new(10.0, away, 0.0),
            Vec3::new(1.0, 0.0, 1.0),
            [0.5, 1.5],
        );
        for (past, met) in [
            (-0.01, Some(true)),
            (0.0, Some(true)),
            (1e-10, (away == 0.0).then_some(false)),
            (0.01, Some(false)),
        ] {
            for (k, way) in [1.0, -1.0].into_iter().enumerate() {
                let [lo, hi] = beside(turn_at(FRAC_PI_4 + way * past))[k];
                let what = format!("{away} off, {past} past, box {k}");
                let hits = ask(&across, &s, [-0.1, lo, 0.1, hi]).unwrap();
                assert!(met.is_none_or(|met| met != hits.is_empty()), "{what}");
                for h in &hits {
                    let CurveSurfaceHit::Point { uv, point, .. } = h else {
                        panic!("{what}: {h:?}");
                    };
                    assert!((lo..=hi).contains(&uv.y), "{what}: {uv:?}");
                    let at = Point3::new(10.0 + FRAC_1_SQRT_2, away, FRAC_1_SQRT_2);
                    assert!(point.distance(at) <= TOL, "{what}: {point:?}");
                }
            }
        }
    }
}

/// A line leaning across a horn torus's axis through its pole meets both halves of the tube there,
/// run either way and as a spline: the outer crossings beside it, `2a / (1 + a^2)` up and down, may
/// fall in one touch with it, which must not go to the other half alone (review of row PF9104).
#[test]
fn a_line_leaning_through_a_horn_toruss_pole_meets_both_halves_there() {
    let s: Surface = Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    for lean in [0.0, 1e-6, 1e-5, 1e-4, 3e-4, 0.001, 0.002, 0.003, 0.01, 0.1] {
        for before in [0.3, 0.41, 0.5, 0.73] {
            for speed in [1.0, 10.0, 37.0] {
                let from = Point3::new(-lean * before * speed, 0.0, -before * speed);
                let way = Vec3::new(lean * speed, 0.0, speed);
                let there = line(from, way, [0.0, 1.0]);
                let back = line(from + way, way * -1.0, [0.0, 1.0]);
                for (k, c) in [&there, &back, &spline(&there), &spline(&back)]
                    .into_iter()
                    .enumerate()
                {
                    for (lo, hi) in [(0.25, 0.5), (0.5, 0.75)] {
                        let what = format!("lean {lean}, {before} of {speed}, curve {k}, {lo}");
                        let hits = ask(c, &s, [0.0, lo, 1.0, hi]).unwrap();
                        let near = |h: &CurveSurfaceHit| match h {
                            CurveSurfaceHit::Point { point, .. } => {
                                point.distance(Point3::ORIGIN) < 1e-12
                            }
                            CurveSurfaceHit::Overlap { .. } => false,
                        };
                        assert!(hits.iter().any(near), "{what}: {hits:?}");
                    }
                }
            }
        }
    }
}

/// A spline of two pieces: the first goes through a horn torus's pole at 0, the second touches the
/// inner wall at height `h` a hundredth of a millimetre further on, the curve leaving the wall
/// between. The two are hits of their own: the pole is not to take the other's place, nor be given
/// twice (review of row PF9104).
#[test]
fn a_touch_beside_a_horn_toruss_pole_keeps_its_own_place() {
    let s: Surface = Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    for h in [0.001_f64, 0.002, 0.0028] {
        let (w, r, z0) = (0.0005, 0.01, 0.0002);
        let (a, b) = (h - w, h + w);
        let root = (1.0 - h * h).sqrt();
        let (x, k) = (1.0 - root, h / root);
        let from = r + x - k * w;
        let points = [
            (0.0, -0.01),
            (0.0, -0.0049),
            (0.0, z0),
            (from * 0.5, (z0 + a) * 0.5),
            (from, a),
            (x - r, h),
            (r + x + k * w, b),
        ]
        .map(|(x, z)| [x, 0.0, z]);
        let knots = [-0.01, -0.01, -0.01, z0, z0, a, a, b, b, b];
        for back in [false, true] {
            let (mut points, mut knots) = (points.to_vec(), knots.to_vec());
            if back {
                points.reverse();
                knots.reverse();
                knots = knots.iter().map(|k| -k).collect();
            }
            let n = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, None).unwrap();
            let ce = n.domain();
            let c = (Curve::Nurbs(Arc::new(n)), ce);
            for (lo, hi, met) in [(0.25, 0.5, vec![0.0, h]), (0.5, 0.75, vec![0.0])] {
                let what = format!("height {h}, back {back}, from {lo}");
                let mut found: Vec<f64> = ask(&c, &s, [0.0, lo, 1.0, hi])
                    .unwrap()
                    .iter()
                    .map(|h| match h {
                        CurveSurfaceHit::Point { point, contact, .. } => {
                            assert_eq!(*contact, Contact::Tangent, "{what}");
                            point.z
                        }
                        CurveSurfaceHit::Overlap { .. } => panic!("{what}: {h:?}"),
                    })
                    .collect();
                found.sort_by(f64::total_cmp);
                assert_eq!(found.len(), met.len(), "{what}: {found:?}");
                for (z, at) in found.iter().zip(&met) {
                    assert!((z - at).abs() < 1e-9, "{what}: {found:?}");
                }
            }
        }
    }
}

/// A whole circle through a horn torus's pole meets both halves there once, wherever its turn
/// starts: at the pole, a hair to either side of it, or far off.
#[test]
fn a_circle_through_a_horn_toruss_pole_meets_it_over_its_turns_end() {
    let s: Surface = Torus::horn(Frame::WORLD, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    for lean in [0.0, 1e-4, 0.01] {
        // Its tangent at the pole, and the way to its centre.
        let size = fmath::hypot(lean, 1.0);
        let along = Vec3::new(lean / size, 0.0, 1.0 / size);
        let into = Vec3::new(1.0 / size, 0.0, -lean / size);
        for turn in [0.0, 1e-7, -1e-7, 5e-6, -5e-6, 2.0] {
            let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
            let first = into * -cos + along * sin;
            let normal = into.cross(along);
            let centre = Point3::ORIGIN + into * 3.0;
            let f = Frame::new(centre, normal, first).unwrap();
            let round = Circle::new(f, Length::from_mm(3.0), Sense::Forward).unwrap();
            let over = Extent1d::new(0.0, TAU).unwrap();
            let c = (Curve::Circle(round), over);
            for (lo, hi) in [(0.25, 0.5), (0.5, 0.75)] {
                let what = format!("lean {lean}, turned {turn}, from {lo}");
                let hits = ask(&c, &s, [0.0, lo, 1.0, hi]).unwrap();
                let poles = hits.iter().filter(|h| match h {
                    CurveSurfaceHit::Point { point, .. } => point.distance(Point3::ORIGIN) < 1e-12,
                    CurveSurfaceHit::Overlap { .. } => false,
                });
                assert_eq!(poles.count(), 1, "{what}: {hits:?}");
            }
        }
    }
}
