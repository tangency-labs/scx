// Written for solidcorex. Apache-2.0.
//! A curve that lies along a closed net's seam, against a face that runs over the seam (row
//! `PF10413`): the run is told whole, as on a face the seam does not part. And a line that lies along a
//! straight piece of such a net, which bends away smoothly past it, over the seam or not (#1980).
#![allow(clippy::indexing_slicing, clippy::unwrap_used)]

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

/// The control points of a closed curve of degree 2, a span each. Its side at x = 5 is flat from y = -2 to
/// 2, two spans long at `y = 2 u` from its middle (5, 0), where the curve starts.
const ROUNDED: [[f64; 2]; 9] = [
    [5.0, -1.0],
    [5.0, 1.0],
    [5.0, 3.0],
    [4.0, 5.0],
    [-4.0, 5.0],
    [-6.0, 0.0],
    [-4.0, -5.0],
    [4.0, -5.0],
    [5.0, -3.0],
];

/// A wall of height 10 over the closed curve of the control points `poles`, its period their count. The
/// cut lies `turn` spans on from the curve's start. `bulge`: the wall is of degree 2 upwards too, and
/// `1 + bulge` times as wide halfway up, so the side of [`ROUNDED`] is a straight ruling there at
/// `5 (1 + bulge)` and no plane. `turned`: wall and lines are turned by [`placed`].
struct Wall {
    poles: &'static [[f64; 2]],
    turn: usize,
    bulge: f64,
    turned: bool,
}

/// `p` as it is or turned about the origin, by a matrix whose rows are `(2, -1, 2) / 3`, `(2, 2, -1) / 3`
/// and `(-1, 2, 2) / 3`.
fn placed([x, y, z]: [f64; 3], turned: bool) -> [f64; 3] {
    if turned {
        [
            (2.0 * x - y + 2.0 * z) / 3.0,
            (2.0 * x + 2.0 * y - z) / 3.0,
            (-x + 2.0 * y + 2.0 * z) / 3.0,
        ]
    } else {
        [x, y, z]
    }
}

impl Wall {
    fn surface(&self) -> Surface {
        let count = self.poles.len();
        let pole = |k: usize| self.poles[(k + self.turn) % count];
        // the curve passes the middle of two poles at a knot
        let ([a, b], [c, d]) = (pole(0), pole(1));
        let cut = [0.5 * (a + c), 0.5 * (b + d)];
        let section: Vec<[f64; 2]> = [cut]
            .into_iter()
            .chain((1..=count).map(pole))
            .chain([cut])
            .collect();
        let inner = (0..=count).map(|k| k as f64);
        let around = [0.0; 2]
            .into_iter()
            .chain(inner)
            .chain([count as f64; 2])
            .collect();
        let (up, rings) = if self.bulge == 0.0 {
            (vec![0.0, 0.0, 1.0, 1.0], vec![[1.0, 0.0], [1.0, 10.0]])
        } else {
            (
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![[1.0, 0.0], [1.0 + 2.0 * self.bulge, 5.0], [1.0, 10.0]],
            )
        };
        let points = (section.iter())
            .flat_map(|&[x, y]| {
                (rings.iter()).map(move |&[wide, z]| placed([wide * x, wide * y, z], self.turned))
            })
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, around).unwrap(),
            KnotVector::new(rings.len() - 1, up).unwrap(),
            Net::new(section.len(), rings.len(), points).unwrap(),
            None,
        )
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
        .into()
    }

    /// The line from `from` along `way`, over `[0, to]` of its parameter, against the wall over `u`.
    fn hits(
        &self,
        [lo, hi]: [f64; 2],
        from: [f64; 3],
        way: [f64; 3],
        to: f64,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let [from, way] = [from, way].map(|p| placed(p, self.turned));
        let c = Line::new(Point3::from(from), Vec3::from(way)).unwrap();
        intersect_curve(
            &c.into(),
            &Extent1d::new(0.0, to).unwrap(),
            &self.surface(),
            &Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap(),
            Resolution::new(Length::from_mm(TOL)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }
}

/// Each wall with a range of `u` that holds its whole flat side: up to the side's two ends, some way
/// past them, the whole turn from the cut on, and a whole turn about the side's middle. The cut lies in
/// the middle of the side, at either end of it, or across the wall.
fn about_the_flat_side(bulge: f64) -> Vec<(String, Wall, [f64; 2])> {
    let mut all = Vec::new();
    for (turn, middle) in [(0, 0.0), (1, -1.0), (4, 5.0), (8, 1.0)] {
        for turned in [false, true] {
            for u in [
                [middle - 1.0, middle + 1.0],
                [middle - 2.5, middle + 2.5],
                [0.0, 9.0],
                [middle - 4.5, middle + 4.5],
            ] {
                let name = format!("cut {turn} turned {turned} u {u:?}");
                let wall = Wall {
                    poles: &ROUNDED,
                    turn,
                    bulge,
                    turned,
                };
                all.push((name, wall, u));
            }
        }
    }
    all
}

/// Whether `found` is one stretch from `lo` to `hi`, each end as near as an overlap's is held to be
/// ([`CurveSurfaceHit::Overlap`]): the tolerance and a 64th of it, and the rounding.
fn is_run(found: &Result<Vec<CurveSurfaceHit>, SurfaceError>, lo: f64, hi: f64) -> bool {
    let near = |a: f64, b: f64| (a - b).abs() <= TOL * (1.0 + 1.0 / 64.0) + 1e-12;
    matches!(found.as_deref(), Ok([CurveSurfaceHit::Overlap { t }])
        if near(t.min(), lo) && near(t.max(), hi))
}

/// A line along the flat side, either way and at a slant, lies on it from y = -2 to 2 wherever the cut
/// is and however far the range of `u` goes on. Past the flat side the wall bends away by
/// `(|y| - 2)^2 / 8` (#1980: where the range went on, the stretch was told as one touch).
#[test]
fn a_line_on_a_flat_side_lies_on_it_from_end_to_end_wherever_the_cut_is() {
    let mut wrong = Vec::new();
    for (name, wall, u) in about_the_flat_side(0.0) {
        for (from, way) in [
            ([5.0, -10.0, 4.0], [0.0, 1.0, 0.0]),
            ([5.0, 10.0, 4.0], [0.0, -1.0, 0.0]),
            ([5.0, -10.0, 2.0], [0.0, 1.0, 0.3]),
        ] {
            let found = wall.hits(u, from, way, 20.0);
            if !is_run(&found, 8.0, 12.0) {
                wrong.push(format!("{name} along {way:?}: {found:?}"));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} lines:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A line that ends at the middle of the flat side, where one wall has its cut, lies on the side to there.
#[test]
fn a_line_that_ends_on_a_flat_side_lies_on_it_to_its_end_wherever_the_cut_is() {
    let mut wrong = Vec::new();
    for (name, wall, u) in about_the_flat_side(0.0) {
        for (from, way) in [(-10.0, 1.0), (10.0, -1.0)] {
            let found = wall.hits(u, [5.0, from, 4.0], [0.0, way, 0.0], 10.0);
            if !is_run(&found, 8.0, 10.0) {
                wrong.push(format!("{name} along {way}: {found:?}"));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} lines:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// Halfway up a wall that is a tenth wider there its side is the ruling x = 5.5 from y = -2.2 to 2.2, with
/// no plane about it: a line along it lies on it from end to end.
#[test]
fn a_line_on_a_straight_ruling_of_a_bulging_wall_lies_on_it_from_end_to_end() {
    let mut wrong = Vec::new();
    for (name, wall, u) in about_the_flat_side(0.1) {
        for (from, way) in [(-10.0, 1.0), (10.0, -1.0)] {
            let found = wall.hits(u, [5.5, from, 5.0], [0.0, way, 0.0], 20.0);
            if !is_run(&found, 7.8, 12.2) {
                wrong.push(format!("{name} along {way}: {found:?}"));
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} lines:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A line that leans by 1e-8 against the flat side and crosses it in its middle is within 2e-8 of it from
/// end to end: no stretch of it stops, or starts, between the side's two ends.
#[test]
fn a_line_that_leans_against_a_flat_side_has_no_stretch_that_stops_on_it() {
    for (name, wall, u) in about_the_flat_side(0.0) {
        for way in [1.0, -1.0] {
            let found = wall.hits(u, [5.0 - 1e-7, -10.0 * way, 4.0], [1e-8, way, 0.0], 20.0);
            let on_the_side = |t: f64| 8.0 + 0.01 < t && t < 12.0 - 0.01;
            assert!(
                match &found {
                    Ok(v) => v.iter().all(|h| match h {
                        CurveSurfaceHit::Overlap { t } =>
                            !on_the_side(t.min()) && !on_the_side(t.max()),
                        CurveSurfaceHit::Point { .. } => true,
                    }),
                    Err(e) => matches!(e, SurfaceError::Undecided { .. }),
                },
                "{name} along {way}: {found:?}"
            );
        }
    }
}

/// The wall reaches no farther out than its flat side, so a line 0.001 outside it meets nothing.
#[test]
fn a_line_beside_a_flat_side_does_not_meet_it_wherever_the_cut_is() {
    for (name, wall, u) in about_the_flat_side(0.0) {
        for (from, way) in [(-10.0, 1.0), (10.0, -1.0)] {
            let found = wall.hits(u, [5.001, from, 4.0], [0.0, way, 0.0], 20.0);
            assert_eq!(found, Ok(vec![]), "{name} along {way}");
        }
    }
}

/// A line through the middle of the flat side, square to it or at a slant of 45 or 6 degrees, crosses the
/// wall there once, the cut there or not.
#[test]
fn a_line_through_a_flat_side_crosses_it_once_wherever_the_cut_is() {
    for (name, wall, u) in about_the_flat_side(0.0) {
        for way in [[-1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [-0.1, 1.0, 0.1]] {
            let [a, b, c] = way;
            // a parameter of 1 to either side of the crossing
            let found = wall.hits(u, [5.0 - a, -b, 4.0 - c], way, 2.0);
            assert!(
                matches!(found.as_deref(), Ok([CurveSurfaceHit::Point { t, contact: Contact::Crossing, .. }])
                    if (t - 1.0).abs() <= 20.0 * TOL),
                "{name} along {way:?}: {found:?}"
            );
        }
    }
}

/// Each wall over `poles`, its cut at each knot in turn, over a whole turn from the cut on and over one
/// from half a turn before it.
fn cut_anywhere(poles: &'static [[f64; 2]]) -> impl Iterator<Item = (String, Wall, [f64; 2])> {
    let count = poles.len();
    let whole = count as f64;
    (0..count).flat_map(move |turn| {
        [[0.0, whole], [-0.5 * whole, 0.5 * whole]].map(|u| {
            let wall = Wall {
                poles,
                turn,
                bulge: 0.0,
                turned: false,
            };
            (format!("cut {turn} u {u:?}"), wall, u)
        })
    })
}

/// Two flat pieces in one line, from y = -8 to -2 and from 4 to 8, with a dip of 0.001 between them (three
/// quarters of what its one control point is set back by): two stretches, and nothing across the dip.
#[test]
fn a_line_on_two_flat_pieces_with_a_dip_between_lies_on_each() {
    const DIPPED: [[f64; 2]; 15] = [
        [5.0, -1.0],
        [5.0 - 0.004 / 3.0, 1.0],
        [5.0, 3.0],
        [5.0, 5.0],
        [5.0, 7.0],
        [5.0, 9.0],
        [4.0, 11.0],
        [-4.0, 11.0],
        [-6.0, 0.0],
        [-4.0, -11.0],
        [4.0, -11.0],
        [5.0, -9.0],
        [5.0, -7.0],
        [5.0, -5.0],
        [5.0, -3.0],
    ];
    for (name, wall, u) in cut_anywhere(&DIPPED) {
        for (from, way, ends) in [
            (-20.0, 1.0, [[12.0, 18.0], [24.0, 28.0]]),
            (20.0, -1.0, [[12.0, 16.0], [22.0, 28.0]]),
        ] {
            let found = wall.hits(u, [5.0, from, 4.0], [0.0, way, 0.0], 40.0);
            let each = |k: usize| {
                found
                    .clone()
                    .map(|v| v.get(k).copied().into_iter().collect())
            };
            assert!(
                found.as_ref().is_ok_and(|v| v.len() == 2)
                    && (0..2).all(|k| is_run(&each(k), ends[k][0], ends[k][1])),
                "{name} along {way}: {found:?}"
            );
        }
    }
}

/// Corners that leave the line by `1e-4 s^2 / 2` at `|y| = 2 + 2 s` at first, so that it is within the
/// tolerance of the wall for 0.28 past either end of the flat side: the stretch ends with the side.
#[test]
fn a_line_on_a_flat_side_with_slow_corners_lies_on_the_flat_side_alone() {
    const SLOW: [[f64; 2]; 11] = [
        [5.0, -1.0],
        [5.0, 1.0],
        [5.0, 3.0],
        [5.0 - 1e-4, 5.0],
        [4.0, 7.0],
        [-4.0, 7.0],
        [-6.0, 0.0],
        [-4.0, -7.0],
        [4.0, -7.0],
        [5.0 - 1e-4, -5.0],
        [5.0, -3.0],
    ];
    for (name, wall, u) in cut_anywhere(&SLOW) {
        for (from, way) in [(-10.0, 1.0), (10.0, -1.0)] {
            let found = wall.hits(u, [5.0, from, 4.0], [0.0, way, 0.0], 20.0);
            assert!(is_run(&found, 8.0, 12.0), "{name} along {way}: {found:?}");
        }
    }
}

/// A side bent by less than half the tolerance is within it from end to end and straight nowhere: a
/// touch, or undecided, and no stretch.
#[test]
fn a_line_on_a_side_that_is_only_nearly_flat_is_no_stretch() {
    const BENT: [[f64; 2]; 9] = [
        [5.0 - 4e-7, -1.0],
        [5.0 - 4e-7, 1.0],
        [5.0, 3.0],
        [4.0, 5.0],
        [-4.0, 5.0],
        [-6.0, 0.0],
        [-4.0, -5.0],
        [4.0, -5.0],
        [5.0, -3.0],
    ];
    for (name, wall, u) in cut_anywhere(&BENT) {
        for (from, way) in [(-10.0, 1.0), (10.0, -1.0)] {
            let found = wall.hits(u, [5.0, from, 4.0], [0.0, way, 0.0], 20.0);
            let touch = |h: &CurveSurfaceHit| matches!(h, CurveSurfaceHit::Point { .. });
            assert!(
                match &found {
                    Ok(v) => !v.is_empty() && v.iter().all(touch),
                    Err(e) => matches!(e, SurfaceError::Undecided { .. }),
                },
                "{name} along {way}: {found:?}"
            );
        }
    }
}

/// A line that touches a wall bent evenly, `x = 5 - 1e-4 y^2`, on knots of which two pairs, at y = -0.05
/// and 0.05, lie 1e-5 apart: between a pair the wall is straight to rounding, and the line is within the
/// tolerance of it from y = -0.1 to 0.1. It is one touch, somewhere there, and no stretch from pair to pair.
#[test]
fn a_line_that_touches_a_bent_wall_between_close_knots_is_one_touch() {
    let inner = [-0.05 - 1e-5, -0.05, 0.05, 0.05 + 1e-5];
    let knots: Vec<f64> = [-4.0; 3].into_iter().chain(inner).chain([4.0; 3]).collect();
    // the poles of a parabola on any knots: its blossom at each two neighbours
    let points: Vec<[f64; 3]> = (knots[1..knots.len() - 1].windows(2))
        .flat_map(|k| {
            let (x, y) = (5.0 - 1e-4 * k[0] * k[1], 0.5 * (k[0] + k[1]));
            [[x, y, 0.0], [x, y, 10.0]]
        })
        .collect();
    let wall: Surface = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(points.len() / 2, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .into();
    for way in [1.0, -1.0] {
        let line = Line::new(Point3::new(5.0, -3.0 * way, 4.0), Vec3::new(0.0, way, 0.0)).unwrap();
        let found = intersect_curve(
            &line.into(),
            &Extent1d::new(0.0, 6.0).unwrap(),
            &wall,
            &Extent2d::from_bounds(-4.0, 0.0, 4.0, 1.0).unwrap(),
            Resolution::new(Length::from_mm(TOL)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(found.as_deref(), Ok([CurveSurfaceHit::Point { t, contact: Contact::Tangent, .. }])
                if (t - 3.0).abs() <= 0.1),
            "{way}: {found:?}"
        );
    }
}

/// Past `y = 2` the wall goes off the line by a part of the tolerance and is that far off at y = 6, from where
/// it leaves steeply through the line, or away from it.
const fn off_past_the_side(off: f64, steep: f64) -> [[f64; 2]; 12] {
    [
        [5.0, -1.0],
        [5.0, 1.0],
        [5.0, 3.0],
        [5.0 - off, 5.0],
        [5.0 - off, 7.0],
        [5.0 + steep, 9.0],
        [5.0 + steep, 14.0],
        [-6.0, 14.0],
        [-6.0, 0.0],
        [-6.0, -6.0],
        [4.0, -5.0],
        [5.0, -3.0],
    ]
}

/// The wall keeps within the tolerance of the line for two whole spans past the flat side: the stretch
/// goes on over both, up to y = 6, as the strip does that the wall shares with a plane through the line.
/// Where the wall is farther off than the tolerance at y = 6 the second span is not in it, but the first is:
/// it is half as far off at its end. The stretch ends at y = 4, wherever the wall's seam is.
#[test]
fn a_line_on_a_flat_side_goes_on_lying_where_the_wall_keeps_within_the_tolerance() {
    static ALL: [([[f64; 2]; 12], f64); 6] = [
        (off_past_the_side(3e-7, 2.0), 6.0),
        (off_past_the_side(3e-7, -2.0), 6.0),
        (off_past_the_side(9e-7, 2.0), 6.0),
        (off_past_the_side(-9e-7, -2.0), 6.0),
        (off_past_the_side(1.1e-6, 2.0), 4.0),
        (off_past_the_side(-1.1e-6, -2.0), 4.0),
    ];
    for (k, (poles, end)) in ALL.iter().enumerate() {
        for (name, wall, u) in cut_anywhere(poles) {
            // where the stretch ends at the flat side, the way through at y = 6 is a run of its own
            let lies = |found: &Result<Vec<CurveSurfaceHit>, SurfaceError>, lo: f64, hi: f64| {
                let Ok(hits) = found else {
                    return false;
                };
                let (runs, points): (Vec<_>, Vec<_>) =
                    (hits.iter()).partition(|h| matches!(h, CurveSurfaceHit::Overlap { .. }));
                let runs = runs.into_iter().copied().collect();
                is_run(&Ok(runs), lo, hi) && points.len() == usize::from(*end < 6.0)
            };
            let up = wall.hits(u, [5.0, -10.0, 4.0], [0.0, 1.0, 0.0], 18.0);
            assert!(lies(&up, 8.0, 10.0 + end), "{k} {name}: {up:?}");
            let down = wall.hits(u, [5.0, 8.0, 4.0], [0.0, -1.0, 0.0], 18.0);
            assert!(lies(&down, 8.0 - end, 10.0), "{k} {name}: {down:?}");
        }
    }
}

/// A line that starts on the span past the flat side, at y = 3, where the wall is bent already: it lies
/// on the wall up to y = 6 all the same, as a longer line does, and from its other end too. The flat side
/// is out of its reach.
#[test]
fn a_line_that_starts_past_a_flat_side_lies_on_the_wall_as_a_longer_one_does() {
    static ALL: [[[f64; 2]; 12]; 4] = [
        off_past_the_side(3e-7, 2.0),
        off_past_the_side(3e-7, -2.0),
        off_past_the_side(9e-7, 2.0),
        off_past_the_side(-9e-7, -2.0),
    ];
    for (k, poles) in ALL.iter().enumerate() {
        for (name, wall, u) in cut_anywhere(poles) {
            let up = wall.hits(u, [5.0, 3.0, 4.0], [0.0, 1.0, 0.0], 5.0);
            assert!(is_run(&up, 0.0, 3.0), "{k} {name}: {up:?}");
            let down = wall.hits(u, [5.0, 8.0, 4.0], [0.0, -1.0, 0.0], 5.0);
            assert!(is_run(&down, 2.0, 5.0), "{k} {name}: {down:?}");
        }
    }
}

/// A line 4e-7 inside a flat side whose wall bends in by 9e-7 past it goes through the wall between y = 2 and
/// 4, and is within the tolerance of it from y = 1 to 6. It is one run, wherever the wall is cut: the
/// search had one on either side of a stretch with no crossing and no turn.
#[test]
fn a_line_that_goes_through_the_wall_inside_the_tolerance_is_one_run() {
    static ALL: [[[f64; 2]; 12]; 2] = [off_past_the_side(9e-7, 2.0), off_past_the_side(9e-7, -2.0)];
    for (k, poles) in ALL.iter().enumerate() {
        for (name, wall, u) in cut_anywhere(poles) {
            let up = wall.hits(u, [5.0 - 4e-7, 1.0, 4.0], [0.0, 1.0, 0.0], 5.0);
            assert!(is_run(&up, 0.0, 5.0), "{k} {name}: {up:?}");
            let down = wall.hits(u, [5.0 - 4e-7, 6.0, 4.0], [0.0, -1.0, 0.0], 5.0);
            assert!(is_run(&down, 0.0, 5.0), "{k} {name}: {down:?}");
        }
    }
}

/// The wall is off the line by more than the tolerance at y = 6, so the strip beside the flat side ends at the
/// knot y = 4, and from y = 3 on the wall only bends away: a line that starts there has no turn on it, and lies on
/// the wall to the knot as a longer one does.
#[test]
fn a_line_that_starts_where_the_wall_bends_away_lies_on_it_to_the_strips_knot() {
    static ALL: [[[f64; 2]; 12]; 4] = [
        off_past_the_side(1.1e-6, 2.0),
        off_past_the_side(1.1e-6, -2.0),
        off_past_the_side(-1.1e-6, 2.0),
        off_past_the_side(-1.1e-6, -2.0),
    ];
    for (k, poles) in ALL.iter().enumerate() {
        for (name, wall, u) in cut_anywhere(poles) {
            let up = wall.hits(u, [5.0, 3.0, 4.0], [0.0, 1.0, 0.0], 2.9);
            assert!(is_run(&up, 0.0, 1.0), "{k} {name}: {up:?}");
            let down = wall.hits(u, [5.0, 5.9, 4.0], [0.0, -1.0, 0.0], 2.9);
            assert!(is_run(&down, 1.9, 2.9), "{k} {name}: {down:?}");
        }
    }
}

/// The spans read past the flat side are paid for: one unit short is the budget's own answer, a set stop
/// the stop's.
#[test]
fn a_stretch_past_a_flat_side_is_paid_for_and_stops() {
    static POLES: [[f64; 2]; 12] = off_past_the_side(9e-7, 2.0);
    let wall = Wall {
        poles: &POLES,
        turn: 0,
        bulge: 0.0,
        turned: false,
    };
    // over the flat side, and from past it on
    for (from, lo, hi) in [(-10.0, 8.0, 16.0), (3.0, 0.0, 3.0)] {
        let line: Curve = Line::new(Point3::new(5.0, from, 4.0), Vec3::Y)
            .unwrap()
            .into();
        let ask = |budget: &mut Budget, stop: &Stop| {
            intersect_curve(
                &line,
                &Extent1d::new(0.0, 8.0 - from).unwrap(),
                &wall.surface(),
                &Extent2d::from_bounds(0.0, 0.0, 12.0, 1.0).unwrap(),
                Resolution::new(Length::from_mm(TOL)).unwrap(),
                budget,
                stop,
            )
        };
        let mut all = Budget::unlimited();
        assert!(is_run(&ask(&mut all, &Stop::new()), lo, hi));
        let cost = all.used();
        assert!(is_run(&ask(&mut Budget::new(cost), &Stop::new()), lo, hi));
        for short in 1..=40 {
            let got = ask(&mut Budget::new(cost - short), &Stop::new());
            assert!(
                matches!(got, Err(SurfaceError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let got = ask(&mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(SurfaceError::Stopped)), "{got:?}");
    }
}
