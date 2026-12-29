// Written for solidcorex. Apache-2.0.
//! A curve that lies along a closed net's seam, against a face that runs over the seam (row
//! `PF10413`): the run is told whole, as on a face the seam does not part.
#![allow(clippy::unwrap_used)]

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Contact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve, intersect_curve_ranged,
};

const TOL: f64 = 1e-6;

/// Four cubic quarters round the z axis, closed at (`foot`, 0, 0), each 2.7e-4 of the radius off the
/// circle at most; radius `foot` at z = 0 and `head` at z = 5, held as repeating. `bent`: the first
/// quarter leaves the seam as two flat strips instead, the first `bent[0]` tolerances wide along the
/// seam's plane, the next leaning off it by `bent[1]`.
fn tube(foot: f64, head: f64, bent: Option<[f64; 2]>) -> Surface {
    let k = 4.0 / 3.0 * (sqrt(2.0) - 1.0);
    let mut round = Vec::new();
    for [x, y] in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        let turned = |a: f64, b: f64| [a * x - b * y, a * y + b * x];
        round.extend([turned(1.0, 0.0), turned(1.0, k), turned(k, 1.0)]);
    }
    round.push([1.0, 0.0]);
    let mut joins = vec![0.25, 0.5, 0.75];
    if let Some([wide, slope]) = bent {
        let y = wide * TOL;
        let x = slope * (1.0 - y);
        let strips = [
            [1.0, y / 6.0],
            [1.0, y / 3.0],
            [1.0, y / 2.0],
            [1.0 + x / 6.0, y / 2.0 + (1.0 - y) / 6.0],
            [1.0 + x / 3.0, y / 2.0 + (1.0 - y) / 3.0],
            [1.0 + x / 2.0, 0.5],
            [1.0 + 2.0 * x / 3.0, 0.5 + (1.0 - y) / 6.0],
            [k, 1.0],
        ];
        round.splice(1..3, strips);
        joins.splice(0..0, [wide * 1e-7, 0.09]);
    }
    let points = round
        .iter()
        .flat_map(|[x, y]| [[foot * x, foot * y, 0.0], [head * x, head * y, 5.0]])
        .collect();
    let mut knots = vec![0.0; 4];
    for at in joins {
        knots.extend([at; 3]);
    }
    knots.extend([1.0; 4]);
    let around = KnotVector::new(3, knots).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(around, up, Net::new(round.len(), 2, points).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
        .into()
}

fn hits(
    points: Vec<[f64; 3]>,
    s: &Surface,
    from: f64,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let ends = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let c = NurbsCurve::new(KnotVector::new(3, ends.to_vec()).unwrap(), points, None).unwrap();
    let over = Extent2d::from_bounds(from, 0.0, 0.25, 1.0).unwrap();
    let zone = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect_curve(
        &Curve::from(c),
        &Extent1d::new(0.0, 1.0).unwrap(),
        s,
        &over,
        zone,
        &mut Budget::new(400_000),
        &Stop::new(),
    )
}

/// A curve about the seam's top end, straight but for `off` its control points stand off the wall:
/// its middle `at` along the ring and up, its half length `half`, `[ring, up, out]` its way.
fn about_the_top(at: [f64; 3], way: [f64; 3], half: f64, off: [f64; 4]) -> Vec<[f64; 3]> {
    let frame = |[ring, up, out]: [f64; 3]| Vec3::new(out, ring, up);
    let way = *frame(way).normalized().unwrap();
    [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0]
        .into_iter()
        .zip(off)
        .map(|(along, off)| {
            let p = Point3::new(2.0, 0.0, 5.0)
                + frame(at) * TOL
                + way * (half * along)
                + Vec3::X * (off * TOL);
            [p.x, p.y, p.z]
        })
        .collect()
}

/// Short bows along the top over the seam, `h + 0.4 s + s^2` tolerances off the wall at `s` from -1 to
/// 1 (lines 18/91 and 18/102 of the table that lost them): one run, from the start to where that is 1,
/// at `s = 1` and at `s = 0.820`.
#[test]
fn a_short_bow_over_the_seam_is_one_run() {
    let bow = [1.0, -1.0 / 3.0, -1.0 / 3.0, 1.0];
    for (ring, turn, h, end) in [(0.6, 0.01, -0.4, 1.0), (0.0, 0.0, 0.0, 0.910)] {
        let way = [fmath::cos(turn), fmath::sin(turn), 0.02];
        let points = about_the_top([ring, 0.05, h], way, 2e-5, bow);
        let found = hits(points, &tube(2.0, 2.0, None), -0.25).unwrap();
        assert!(
            matches!(found[..], [CurveSurfaceHit::Overlap { t }]
                if t.min() <= 0.0 && (t.max() - end).abs() < 0.01),
            "{h}: {found:?}"
        );
    }
}

/// Two strips joined at a bend too slight for the net to be read as creased (0.8 and 0.46 degrees),
/// 30 and 1 tolerances past the seam: the curve lies on the first and leaves the second by 3.39 and
/// 1.16 tolerances. A run there may not hold a place farther off than the tolerance; left undecided.
#[test]
fn a_curve_that_leaves_a_strip_past_a_slight_bend_is_not_told_as_lying_on_it() {
    let b = 0.05;
    for (wide, slope, h, tilt) in [(30.0, 0.014, 0.0, -0.005), (1.0, -0.008, 0.9, 0.005)] {
        let points = about_the_top(
            [0.6, 0.05, h],
            [1.0, 0.0, tilt],
            300.0 * TOL,
            [b, -b / 3.0, -b / 3.0, b],
        );
        let found = hits(points, &tube(2.0, 2.0, Some([wide, slope])), -0.25);
        assert!(
            matches!(found, Err(SurfaceError::Undecided { .. })),
            "{wide}: {found:?}"
        );
    }
}

/// A curve that rises through the wall's level once, just past its top end, `at` tolerances along the
/// ring from the seam where it has the height `h`, `0.02` a tolerance: it crosses 16 tolerances and more
/// past the seam. The part before the seam is nearest it at the seam, for the part ends there: that is
/// no touch, and beside the crossing it was told as one (row `PF9162`).
#[test]
fn a_curve_that_crosses_once_past_the_seam_does_not_also_touch_at_it() {
    for (h, tilt) in [(-0.8, 0.02), (0.4, -0.02), (0.05, -0.02), (-0.4, 0.02)] {
        for (ring, up) in [(-0.6, 0.05), (-0.1, 0.7), (0.1, 0.3)] {
            for back in [1.0, -1.0] {
                let way = [back, 0.0, back * tilt];
                let points = about_the_top([ring, up, h], way, 1e-3, [0.0; 4]);
                let found = hits(points, &tube(2.0, 2.0, None), -0.25);
                assert!(
                    match &found {
                        Ok(v) => matches!(
                            v[..],
                            [CurveSurfaceHit::Point {
                                contact: Contact::Crossing,
                                ..
                            }]
                        ),
                        Err(e) => matches!(e, SurfaceError::Undecided { .. }),
                    },
                    "{h} {ring} {up} {back}: {found:?}"
                );
            }
        }
    }
}

/// A bow that comes nearest the wall over the seam or a third of a tolerance beside it: a part is nearest
/// it at the cut, and the next one tells the same touch.
#[test]
fn a_bow_least_at_the_seam_is_one_touch_there() {
    for ring in [0.0, 0.3, -0.3] {
        for back in [1.0, -1.0] {
            let bow = [300.0, -100.0, -100.0, 300.0];
            let points = about_the_top([ring, -4.0, 0.5], [back, 0.0, 0.0], 1e-3, bow);
            let found = hits(points, &tube(2.0, 2.0, None), -0.25);
            assert!(
                matches!(found.as_deref(), Ok([CurveSurfaceHit::Point { t, contact: Contact::Tangent, .. }])
                    if (t - 0.5).abs() < 1e-6),
                "{ring} {back}: {found:?}"
            );
        }
    }
}

/// A flat S within the tolerance of a flat strip over the seam, through its level 3 tolerances before
/// it and out of the tolerance 7 past it: one stretch, which the part before the seam told as a touch
/// where the S crosses the strip's level and the next one as a run from the seam on.
#[test]
fn a_flat_s_over_the_seam_is_not_a_touch_and_a_run() {
    let s = [-3.0, 1.0, -1.0, 3.0];
    let points = about_the_top([-3.0, 0.05, 0.4], [1.0, 0.0, 0.0], 2e-5, s);
    let found = hits(points, &tube(2.0, 2.0, Some([30.0, -0.002])), -0.25);
    assert!(
        match &found {
            Ok(v) => matches!(v[..], [CurveSurfaceHit::Overlap { .. }]),
            Err(e) => matches!(e, SurfaceError::Undecided { .. }),
        },
        "{found:?}"
    );
}

/// A quarter of a ball of radius `r` about the origin, up to its pole: the face ends at the net's
/// seam, `u = 0`. A line comes in over that side 0.8 tolerances inside the ball, 0.3 % of the radius
/// from the pole, and passes the wall once, 600 and 4,000 tolerances on: the way in is no touch beside
/// that crossing (lines 75/148 and 85/142 of the table that told them).
#[test]
fn a_line_in_over_a_seam_side_does_not_also_touch_it() {
    let h = 4.0 / 3.0 * (sqrt(2.0) - 1.0);
    let mut ring = Vec::new();
    for [x, y] in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        let turned = |a: f64, b: f64| [a * x - b * y, a * y + b * x];
        ring.extend([turned(1.0, 0.0), turned(1.0, h), turned(h, 1.0)]);
    }
    ring.push([1.0, 0.0]);
    let meridian = [
        [0.0, -1.0],
        [h, -1.0],
        [1.0, -h],
        [1.0, 0.0],
        [1.0, h],
        [h, 1.0],
        [0.0, 1.0],
    ];
    let knots = |joins: &[f64]| {
        let inner = joins.iter().flat_map(|&at| [at; 3]);
        let all = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]);
        KnotVector::new(3, all.collect()).unwrap()
    };
    for (r, from, way) in [
        (
            1.0,
            [0.0219627842375, -0.00721752298412, 0.999913392197],
            [-0.932616746289, 0.360845986905, 0.00402222275251],
        ),
        (
            10.0,
            [0.0331569370154, -0.0200029737138, 9.99994530163],
            [-0.0016212773639, 0.999998685679, 9.99994742709e-06],
        ),
    ] {
        let points = (ring.iter())
            .flat_map(|[x, y]| meridian.map(|[out, up]| [r * x * out, r * y * out, r * up]));
        let net = Net::new(13, 7, points.collect()).unwrap();
        let ball = NurbsSurface::new(knots(&[0.25, 0.5, 0.75]), knots(&[0.5]), net, None).unwrap();
        let [x, y, z] = from;
        let [a, b, c] = way;
        let line = Line::new(Point3::new(x, y, z), Vec3::new(a, b, c)).unwrap();
        let found = intersect_curve(
            &line.into(),
            &Extent1d::new(0.0, 0.04).unwrap(),
            &ball.into(),
            &Extent2d::from_bounds(0.0, 0.0, 0.25, 1.0).unwrap(),
            Resolution::new(Length::from_mm(TOL)).unwrap(),
            &mut Budget::new(400_000),
            &Stop::new(),
        );
        assert!(
            match &found {
                Ok(v) => matches!(
                    v[..],
                    [CurveSurfaceHit::Point {
                        contact: Contact::Crossing,
                        ..
                    }]
                ),
                Err(e) => matches!(e, SurfaceError::Undecided { .. }),
            },
            "{r}: {found:?}"
        );
    }
}

/// A ring closed both ways, its box over the corner where its two seams meet, and lines that pass the wall
/// once beside it, 0.4 or 0.8 tolerances off it or inside it at the corner: no part that ends at a seam there
/// tells a touch beside the crossing. A line may be undecided. (The stretch within the tolerance about
/// the corner can still be told as an overlap of its own beside the crossing.)
#[test]
fn a_line_through_the_wall_at_the_corner_of_two_seams_is_no_touch() {
    let k = 4.0 / 3.0 * (sqrt(2.0) - 1.0);
    let mut round = Vec::new();
    for [x, y] in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        let turned = |a: f64, b: f64| [a * x - b * y, a * y + b * x];
        round.extend([turned(1.0, 0.0), turned(1.0, k), turned(k, 1.0)]);
    }
    round.push([1.0, 0.0]);
    let points = (round.iter())
        .flat_map(|[x, y]| {
            (round.iter()).map(move |[out, up]| [(3.0 + out) * x, (3.0 + out) * y, *up])
        })
        .collect();
    let knots = || {
        let inner = [0.25, 0.5, 0.75].into_iter().flat_map(|at| [at; 3]);
        let all = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]);
        KnotVector::new(3, all.collect()).unwrap()
    };
    let ring: Surface =
        NurbsSurface::new(knots(), knots(), Net::new(13, 13, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap()
            .with_period(ParamAxis::V)
            .unwrap()
            .into();
    let ask = |at: [f64; 3], way: [f64; 3]| {
        let [out, along, up] = at.map(|x| x * TOL);
        let [a, b, c] = way;
        let line = Line::new(Point3::new(4.0 + out, along, up), Vec3::new(a, b, c)).unwrap();
        intersect_curve(
            &line.into(),
            &Extent1d::new(-1e-3, 1e-3).unwrap(),
            &ring,
            &Extent2d::from_bounds(-0.25, -0.25, 0.25, 0.25).unwrap(),
            Resolution::new(Length::from_mm(TOL)).unwrap(),
            &mut Budget::new(400_000),
            &Stop::new(),
        )
    };
    let no_touch = |found: &Result<Vec<CurveSurfaceHit>, SurfaceError>| match found {
        Ok(v) => {
            !v.is_empty()
                && v.iter().all(|h| match h {
                    CurveSurfaceHit::Point { contact, .. } => *contact == Contact::Crossing,
                    CurveSurfaceHit::Overlap { .. } => true,
                })
        }
        Err(e) => matches!(e, SurfaceError::Undecided { .. }),
    };
    for (b, c) in [(1.0, 1.0), (1.0, -1.0), (1.0, 0.0), (0.0, 1.0)] {
        for (along, up) in [(0.0, 0.0), (0.3, 0.1), (-0.2, 0.4)] {
            for back in [1.0, -1.0] {
                for (h, tilt) in [(-0.8, 0.02), (0.4, -0.02), (0.0, 0.5)] {
                    let way = [back * tilt, back * b, back * c];
                    let found = ask([h, along, up], way);
                    assert!(no_touch(&found), "{h} {way:?} {along} {up}: {found:?}");
                }
            }
        }
    }
}

/// The points of four cubic quarters round the z axis, of radius `r` at height `z`, from the direction
/// `from` on, and their knots.
fn four_quarters(r: f64, z: f64, from: [f64; 2]) -> (Vec<[f64; 3]>, KnotVector) {
    let k = 4.0 / 3.0 * (sqrt(2.0) - 1.0);
    let [x, y] = from;
    let at = |a: f64, b: f64| [r * a, r * b, z];
    let mut points = vec![at(x, y)];
    for [x, y] in [[x, y], [-y, x], [-x, -y], [y, -x]] {
        points.extend(
            [[1.0, k], [k, 1.0], [0.0, 1.0]].map(|[a, b]| at(a * x - b * y, a * y + b * x)),
        );
    }
    let knots = [0.0; 4].into_iter();
    let knots = knots.chain([0.25; 3]).chain([0.5; 3]).chain([0.75; 3]);
    let knots = knots.chain([1.0; 4]).collect();
    (points, KnotVector::new(3, knots).unwrap())
}

/// The hits over `t` of the line round a barrel's belly, of radius 2.2 and from half a turn past the
/// barrel's seam on (at `t` it is at `u = t + 0.5`), with the barrel's face over `u`, as
/// a Boolean asks for them: a curve that lies on the wall is told by its stretches on the face.
fn round_hits(t: [f64; 2], u: [f64; 2]) -> Vec<CurveSurfaceHit> {
    let (points, around) = four_quarters(2.2, 2.5, [-1.0, 0.0]);
    let line = Curve::from(NurbsCurve::new(around.clone(), points, None).unwrap());
    let [low, belly, top] =
        [(2.0, 0.0), (2.4, 2.5), (2.0, 5.0)].map(|(r, z)| four_quarters(r, z, [1.0, 0.0]).0);
    let points = (low.into_iter().zip(belly).zip(top))
        .flat_map(|((a, b), c)| [a, b, c])
        .collect();
    let up = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let barrel = NurbsSurface::new(around, up, Net::new(13, 3, points).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    let (hits, _) = intersect_curve_ranged(
        &line,
        &Extent1d::new(t[0], t[1]).unwrap(),
        &barrel.into(),
        &Extent2d::from_bounds(u[0], 0.0, u[1], 1.0).unwrap(),
        Resolution::new(Length::from_mm(TOL)).unwrap(),
        &mut Budget::new(400_000),
        &Stop::new(),
    )
    .unwrap();
    hits
}

/// A face over the seam from half a turn before it: the line starts in it past the seam, runs beside it
/// along the wall and ends on its other side. That end is a contact of its own (row `PF11683`).
#[test]
fn a_line_beside_its_face_between_two_contacts_leaves_it() {
    let found = round_hits([0.52, 1.0], [-0.5, 0.1]);
    let [
        CurveSurfaceHit::Overlap { t },
        CurveSurfaceHit::Point { t: at, .. },
    ] = found[..]
    else {
        panic!("{found:?}");
    };
    assert!(
        (t.min() - 0.52).abs() < 1e-6 && (t.max() - 0.6).abs() < 1e-6,
        "{t:?}"
    );
    assert!((at - 1.0).abs() < 1e-6, "{at}");
}
