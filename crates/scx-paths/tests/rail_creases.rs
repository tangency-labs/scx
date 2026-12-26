// Written for solidcorex. Apache-2.0.
//! Sweeps by guide rails, sized or stretched, by one rail or two: cut where their walls crease
//! (PF6801), refused where a leaning section folds (PF6917), and what a caller does next with the
//! body, an edge pick and a round along it.
//!
//! Volumes are closed forms. On a straight path the rails size the section by `s(u)`; a profile
//! of area `A` centred on the path in a plane leaning by `a` off square moves with Jacobian
//! `A cos a s^2 (1 - (s' / s) w)`, `w` a point's place along the path from the centre, whose
//! mean is 0: so the volume is `A cos a` times the integral of `s^2` (`s` where it is only
//! stretched one way), however it leans.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_bodyq::{ChainAngles, closest_to_point, tangent_edge_chain};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{
    LawFault, MakeError, Orientation, PathFrame, Rail, RailFit, Rails, Refusal, Shape,
    Stop as Along,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_paths::{
    Caused, PathPiece, PathSeg, PathSweepCause, PathSwept, PointPath, SpaceBezier, sweep_point_path,
};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn region(segments: Vec<Segment>) -> Region {
    Region::new(segments, Vec::new(), Document::default().resolution()).unwrap()
}

fn disc(r: f64) -> Region {
    region(vec![Segment::circle(
        Point2::new(0.0, 0.0),
        r,
        Sense::Forward,
    )])
}

fn square(h: f64) -> Region {
    let q = [(-h, -h), (h, -h), (h, h), (-h, h)].map(|(x, y)| Point2::new(x, y));
    region(
        (0..4)
            .map(|i| Segment::line(q[i], q[(i + 1) % 4]))
            .collect(),
    )
}

/// The plane at the origin leaning `degrees` off square to `+x`, about z.
fn leaning(degrees: f64) -> Frame {
    let (s, c) = fmath::sin_cos(degrees.to_radians());
    Frame::new(Point3::ORIGIN, Vec3::new(c, s, 0.0), Vec3::Z).unwrap()
}

fn path(spans: &[[Point3; 4]]) -> PointPath {
    let segs = spans
        .iter()
        .map(|&c| PathSeg::Bezier(SpaceBezier::cubic(c).unwrap()))
        .collect();
    PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    }
}

/// One straight cubic span along x.
fn straight(length: f64) -> PointPath {
    path(&[[0.0, 1.0, 2.0, 3.0].map(|k| p3(k * length / 3.0, 0.0, 0.0))])
}

/// A line of 3 into a cubic quarter of radius 5, flat on z = 0.
fn line_into_quarter() -> [[Point3; 4]; 2] {
    let rho = 5.0_f64;
    let h = 4.0 / 3.0 * fmath::tan(PI / 8.0) * rho;
    [
        [0.0, 1.0, 2.0, 3.0].map(|x| p3(x, 0.0, 0.0)),
        [
            p3(3.0, 0.0, 0.0),
            p3(3.0 + h, 0.0, 0.0),
            p3(3.0 + rho, rho - h, 0.0),
            p3(3.0 + rho, rho, 0.0),
        ],
    ]
}

/// The length of a cubic by a fine polyline.
fn length(c: &[Point3; 4]) -> f64 {
    let at = |i: u32| {
        SpaceBezier::cubic(*c)
            .unwrap()
            .point(f64::from(i) / 1e5)
            .unwrap()
    };
    (0..100_000).map(|i| at(i).distance(at(i + 1))).sum()
}

fn nurbs(degree: usize, knots: Vec<f64>, points: &[Point3]) -> Rail {
    let points = points.iter().map(|q| [q.x, q.y, q.z]).collect();
    let curve = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None);
    Rail::Nurbs(Arc::new(curve.unwrap()))
}

/// Rails 3 either side of a straight path of 8 in z, with a corner half way from where they run
/// apart by `slope` of that per unit; one of them, or both.
fn bent(slope: f64, two: bool) -> Rails {
    let rail = |z: f64| {
        let end = z * (1.0 + 4.0 * slope);
        let at = [p3(0.0, 0.0, z), p3(4.0, 0.0, z), p3(8.0, 0.0, end)];
        nurbs(1, vec![0.0, 0.0, 1.0, 2.0, 2.0], &at)
    };
    if two {
        Rails::Two(rail(3.0), rail(-3.0))
    } else {
        Rails::One(rail(3.0))
    }
}

fn railed(rails: Rails, fit: RailFit) -> PathFrame {
    PathFrame::Railed { rails, fit }
}

fn sweep(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    proofs: Proofs,
) -> Result<(Brep, PathSwept, Vec<Owed>), PathSweepCause> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mark = scratch.owed_mark();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep_point_path(
        region,
        plane,
        path,
        frame,
        &mut cx,
        &mut Budget::unlimited(),
    )?;
    let owed = scratch.take_owed(mark).iter().map(|n| n.owed).collect();
    Ok((made.body, made.faces, owed))
}

fn full(body: &Brep, what: &str) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(body, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{what}: {:?} {:?}",
        report.list,
        report.undecided
    );
    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
}

fn vol(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// PF6801: a corner of the rails creases the walls of a straight sweep, by one rail or two, sized
/// evenly or stretched, square to the path or leaning 30 degrees: one wall a side of the profile
/// each side of it. The section runs at 1 for 4 and then to 2.
#[test]
fn walls_are_cut_at_a_corner_of_one_rail_or_two_sized_or_stretched() {
    for (region, area, curves) in [(square(0.5), 1.0, 4), (disc(0.5), 0.25 * PI, 1)] {
        for (fit, integral) in [
            (RailFit::Scale, 4.0 + 4.0 * 7.0 / 3.0),
            (RailFit::Stretch, 4.0 + 6.0),
        ] {
            for (two, lean) in [(false, 0.0_f64), (true, 0.0), (false, 30.0), (true, 30.0)] {
                // a leaning circle sized by rails is an ellipse, not held as one (as before)
                if curves == 1 && lean > 0.0 && fit == RailFit::Scale {
                    continue;
                }
                for proofs in BOTH {
                    let what = format!("{curves} curves, {fit:?}, two {two}, {lean}, {proofs:?}");
                    let frame = railed(bent(0.25, two), fit);
                    let (b, made, _) =
                        sweep(&region, &leaning(lean), &straight(8.0), &frame, proofs)
                            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(
                        (b.faces().count(), made.untold),
                        (2 * curves + 2, 0),
                        "{what}"
                    );
                    full(&b, &what);
                    let want = area * fmath::cos(lean.to_radians()) * integral;
                    near(vol(&b), want, 1e-8, &what);
                }
            }
        }
    }
}

/// PF6801 (t2 1222zD): how little a rail turns does not say how little the walls do. A rail ten
/// zones off a straight path of 8 turns half way by `9e-9`, and sizes the section by 1 up to
/// there and to 1.00036 at the end: the top of a square of half width 200 rises by 0.072 mm over
/// the last 4, a turn by the angle of tangent 0.018, 1.0312 degrees. It has its edge there, and
/// a pick along the bar takes both its parts; at half width 50 the turn is 0.258 degrees and the
/// bar has the four walls it was drawn with. By one rail or two opposite, sized or stretched.
#[test]
fn a_rail_that_turns_by_a_hair_near_the_path_creases_a_wide_bar() {
    let end = 1.00036;
    let rail = |z: f64| {
        let at = [p3(0.0, 0.0, z), p3(4.0, 0.0, z), p3(8.0, 0.0, z * end)];
        nurbs(1, vec![0.0, 0.0, 1.0, 2.0, 2.0], &at)
    };
    for (h, parts) in [(200.0, 2), (50.0, 1)] {
        for two in [false, true] {
            for (fit, integral) in [
                (RailFit::Scale, 4.0 + 4.0 * (1.0 + end + end * end) / 3.0),
                (RailFit::Stretch, 4.0 + 2.0 * (1.0 + end)),
            ] {
                for proofs in BOTH {
                    let what = format!("{h}, two {two}, {fit:?}, {proofs:?}");
                    let rails = if two {
                        Rails::Two(rail(1e-4), rail(-1e-4))
                    } else {
                        Rails::One(rail(1e-4))
                    };
                    let (bar, made, _) = sweep(
                        &square(h),
                        &leaning(0.0),
                        &straight(8.0),
                        &railed(rails, fit),
                        proofs,
                    )
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_eq!(
                        (bar.faces().count(), made.untold),
                        (4 * parts + 2, 0),
                        "{what}"
                    );
                    full(&bar, &what);
                    near(vol(&bar), 4.0 * h * h * integral, 1e-7, &what);
                    let across = bar.edges().filter(|e| {
                        let EdgeShape::Curve { curve, interval } = e.shape() else {
                            return false;
                        };
                        [interval.min(), interval.max()]
                            .iter()
                            .all(|&t| (curve.point(t).x - 4.0).abs() < 1e-4)
                    });
                    assert_eq!(across.count(), 4 * (parts - 1), "{what}");
                    let pick = |at: Point3| {
                        tangent_edge_chain(
                            &bar,
                            &[edge_at(&bar, at)],
                            &[],
                            ChainAngles::one(5.0_f64.to_radians()),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap()
                        .edges
                        .len()
                    };
                    assert_eq!(pick(p3(2.0, h, h)), parts, "{what}");
                    if parts == 2 {
                        assert_eq!(pick(p3(4.0, 0.0, h)), 1, "{what}");
                    }
                }
            }
        }
    }
}

/// PF6801 (t2 1227J): a rail level at 1 and then at `1 + d`, the step a run as long as it is high,
/// sizes a square of half width 10: its top steps up by `10 d` over `d`, two edges a turn of 84
/// degrees each. A zone and a half long the step has a face a side. Within a zone no two sections stand for it: refused at the
/// step where it moves the walls by more than half the zone, and none where it does not.
#[test]
fn a_short_step_of_a_rail_is_never_smoothed_away() {
    let go = |d: f64, h: f64, back: bool, proofs: Proofs| {
        let mut at = vec![
            p3(0.0, 0.0, 1.0),
            p3(4.0, 0.0, 1.0),
            p3(4.0 + d, 0.0, 1.0 + d),
            p3(8.0, 0.0, 1.0 + d),
        ];
        if back {
            at.reverse();
        }
        let rail = nurbs(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0], &at);
        let frame = railed(Rails::One(rail), RailFit::Scale);
        sweep(&square(h), &leaning(0.0), &straight(8.0), &frame, proofs)
    };
    for proofs in BOTH {
        for back in [false, true] {
            let what = format!("{back} {proofs:?}");
            let d = 1.5e-5;
            let (b, made, _) = go(d, 10.0, back, proofs).unwrap();
            assert_eq!((b.faces().count(), made.untold), (14, 0), "{what}");
            full(&b, &what);
            near(vol(&b), 400.0 * (8.0 + 8.0 * d), 1e-9, &what);
            let e = go(5e-6, 10.0, back, proofs).unwrap_err();
            assert!(
                matches!(
                    e,
                    PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Rail {
                        rail: 0,
                        fault: scx_make::RailFault::Crowded,
                        ..
                    })))
                ),
                "{what}: {e:?}"
            );
            let (b, _, _) = go(5e-6, 0.25, back, proofs).unwrap();
            assert_eq!(b.faces().count(), 6, "{what}");
            full(&b, &what);
        }
    }
}

/// PF6801 (t2 1240N): the step of 2^-18 is as high however far from the origin the setup lies, 2^28
/// along y, where the world's rounding is 6e-8 and every coordinate is still exact: a section of half
/// width 10 is refused there as at the origin, and one of a quarter is the bar without the step.
#[test]
fn a_short_step_far_from_the_origin_is_no_rounding() {
    let d = scx_num::rational::scale_by_pow2(1.0, -18);
    for far in [0.0, scx_num::rational::scale_by_pow2(1.0, 28)] {
        let to = Vec3::Y * far;
        let rail = nurbs(
            1,
            vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0],
            &[
                p3(0.0, far, 1.0),
                p3(4.0, far, 1.0),
                p3(4.0 + d, far, 1.0 + d),
                p3(8.0, far, 1.0 + d),
            ],
        );
        let frame = railed(Rails::One(rail), RailFit::Scale);
        let along = path(&[[0.0, 1.0, 2.0, 3.0].map(|k| p3(k * 8.0 / 3.0, 0.0, 0.0) + to)]);
        let plane = Frame::new(Point3::ORIGIN + to, Vec3::X, Vec3::Z).unwrap();
        for proofs in BOTH {
            let what = format!("{far} {proofs:?}");
            let e = sweep(&square(10.0), &plane, &along, &frame, proofs).unwrap_err();
            assert!(
                matches!(
                    e,
                    PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::Rail {
                        rail: 0,
                        fault: scx_make::RailFault::Crowded,
                        ..
                    })))
                ),
                "{what}: {e:?}"
            );
            let (b, _, _) = sweep(&square(0.25), &plane, &along, &frame, proofs).unwrap();
            assert_eq!(b.faces().count(), 6, "{what}");
            near(vol(&b), 0.25 * (8.0 + 8.0 * d), 1e-6, &what);
        }
    }
}

/// A rail of `n` legs beside the path, no two of them in line by a hair: the bar is the one it
/// is by a straight rail, and its knots cost it no more than their number.
#[test]
fn a_rail_of_many_legs_sweeps_as_a_straight_one() {
    let n = 400;
    let at: Vec<Point3> = (0..=n)
        .map(|i| {
            let z = if i % 2 == 0 { 3.0 } else { 3.0 + 1e-9 };
            p3(8.0 * f64::from(i) / f64::from(n), 0.0, z)
        })
        .collect();
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(f64::from));
    knots.push(f64::from(n));
    let frame = railed(Rails::One(nurbs(1, knots, &at)), RailFit::Scale);
    let (b, made, _) = sweep(
        &square(0.5),
        &leaning(0.0),
        &straight(8.0),
        &frame,
        Proofs::Prove,
    )
    .unwrap();
    assert_eq!((b.faces().count(), made.untold), (6, 0));
    full(&b, "many legs");
    near(vol(&b), 8.0, 1e-8, "many legs");
}

/// PF6917: a rail that starts a hair before the path's first plane, within the resolution, is
/// taken to start on it: that section is no exact crossing, so what lies between the stations is
/// owed, and is not where the rail starts on the plane.
#[test]
fn a_rail_whose_end_is_taken_to_reach_the_plane_owes_what_lies_between() {
    for (start, owes) in [(0.0, false), (-5e-6, true)] {
        let rail = Rail::Line {
            from: p3(start, 0.0, 3.0),
            to: p3(2.0, 0.0, 3.1),
        };
        let frame = railed(Rails::One(rail), RailFit::Scale);
        let (_, _, owed) = sweep(
            &square(1.2),
            &leaning(10.0),
            &straight(2.0),
            &frame,
            Proofs::Prove,
        )
        .unwrap();
        assert_eq!(owed.contains(&Owed::LeanFold), owes, "{start}: {owed:?}");
    }
}

/// PF6801: rails that run beside the path all along leave the section as it is, so a disc leaning
/// 70 degrees creases where the line meets the quarter and is `pi r^2 L cos 70`, by two rails and
/// by one or two stretched.
#[test]
fn walls_are_cut_at_the_path_s_joint_by_two_rails_and_stretched() {
    let spans = line_into_quarter();
    let beside = |z: f64| {
        let at: Vec<Point3> = spans[0]
            .iter()
            .chain(&spans[1][1..])
            .map(|&q| q + Vec3::Z * z)
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        nurbs(3, knots, &at)
    };
    let along: f64 = spans.iter().map(length).sum();
    let want = PI * 1.54 * 1.54 * along * fmath::cos(70.0_f64.to_radians());
    for (two, fit) in [
        (true, RailFit::Scale),
        (false, RailFit::Stretch),
        (true, RailFit::Stretch),
    ] {
        let what = format!("two {two}, {fit:?}");
        let rails = if two {
            Rails::Two(beside(3.0), beside(-3.0))
        } else {
            Rails::One(beside(3.0))
        };
        let (b, made, _) = sweep(
            &disc(1.54),
            &leaning(70.0),
            &path(&spans),
            &railed(rails, fit),
            Proofs::Prove,
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!((b.faces().count(), made.untold), (4, 0), "{what}");
        full(&b, &what);
        near(vol(&b), want, 3e-7, &what);
    }
}

/// PF6917: a square of half width 1.2 leaning 70 degrees, sized by a rail at `1 + g u`. A point of it
/// `w` ahead of the path's start along the path moves on at `1 - g w` of the path's speed at the
/// start. Beside the path, its centre 2.4 up its own plane, `w` goes up to `3.6 sin 70 = 3.383`: at
/// `g = 0.31` a side runs back through its own section, refused, and at 0.28 none does and the body
/// is its closed form, `A cos 70 ((k^3 - 1) / 3g - c (k^2 - 1) / 2)`, `c` the centre's `w` and `k` the
/// size at the end. Stretched across only, no point moves along the path, and `g = 1` builds.
///
/// Round the path `w` goes up to 1.128, and past `g = 0.887` a side runs back too, by thousandths of
/// the path's speed at 0.89. But the walls only flare past the start cap's plane, outside the cap, and
/// each lies on its own rays from the path (`scx_make::shown_clear`): the body is simple and is built,
/// wherever it lies, as along a line. Two rails as one.
///
/// What lies between the stations is owed ([`Owed::LeanFold`]) where the rails' control points do
/// not prove the walls clear, and not where the profile is square to the straight path.
#[test]
fn a_leaning_section_by_rails_is_refused_where_it_folds_beside_the_path_and_owes_what_lies_between()
{
    let rails = |g: f64, two: bool, by: Vec3| {
        let rail = |z: f64| Rail::Line {
            from: p3(0.0, 0.0, z) + by,
            to: p3(2.0, 0.0, z * (1.0 + 2.0 * g)) + by,
        };
        if two {
            Rails::Two(rail(3.0), rail(-3.0))
        } else {
            Rails::One(rail(3.0))
        }
    };
    let go = |lean: f64, g: f64, two: bool, fit: RailFit, proofs: Proofs| {
        let frame = railed(rails(g, two, Vec3::ZERO), fit);
        sweep(&square(1.2), &leaning(lean), &straight(2.0), &frame, proofs)
    };
    let beside = {
        let c = [(-1.2, 1.2), (1.2, 1.2), (1.2, 3.6), (-1.2, 3.6)].map(|(x, y)| Point2::new(x, y));
        region(
            (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect(),
        )
    };
    let (sin, cos) = fmath::sin_cos(70.0_f64.to_radians());
    let slab = 5.76 * cos;
    let cubes = |g: f64| ((1.0 + 2.0 * g) * (1.0 + 2.0 * g) * (1.0 + 2.0 * g) - 1.0) / (3.0 * g);
    for two in [false, true] {
        for proofs in BOTH {
            let what = format!("two {two}, {proofs:?}");
            let off = |g: f64| {
                let frame = railed(rails(g, two, Vec3::ZERO), RailFit::Scale);
                sweep(&beside, &leaning(70.0), &straight(2.0), &frame, proofs)
            };
            let e = off(0.31).unwrap_err();
            assert_eq!(e.name(), "sweep_law", "{what}: {e:?}");
            let (b, _, owed) = off(0.28).unwrap();
            assert!(owed.contains(&Owed::LeanFold), "{what}: {owed:?}");
            full(&b, &what);
            let k = 1.0 + 2.0 * 0.28;
            let want = slab * (cubes(0.28) - 2.4 * sin * (k * k - 1.0) / 2.0);
            near(vol(&b), want, 1e-8, &what);
            for (fit, g, integral) in [
                (RailFit::Scale, 0.8, cubes(0.8)),
                (RailFit::Scale, 1.0, cubes(1.0)),
                (RailFit::Stretch, 1.0, 4.0),
            ] {
                let (b, _, owed) = go(70.0, g, two, fit, proofs).unwrap();
                assert!(owed.contains(&Owed::LeanFold), "{what}: {owed:?}");
                full(&b, &what);
                near(vol(&b), slab * integral, 1e-8, &what);
            }
            for far in [0.0, 1e4] {
                let by = Vec3::new(far, -far, far);
                let at = leaning(70.0);
                let plane = Frame::new(Point3::ORIGIN + by, at.z().as_vec(), Vec3::Z).unwrap();
                let line = [0.0, 1.0, 2.0, 3.0].map(|k| p3(k * 2.0 / 3.0, 0.0, 0.0) + by);
                let frame = railed(rails(0.89, two, by), RailFit::Scale);
                let (b, ..) = sweep(&square(1.2), &plane, &path(&[line]), &frame, proofs).unwrap();
                full(&b, &what);
                near(vol(&b), slab * cubes(0.89), 1e-7, &what);
            }
            let (_, _, owed) = go(0.0, 0.8, two, RailFit::Scale, proofs).unwrap();
            assert!(!owed.contains(&Owed::LeanFold), "{what}: {owed:?}");
        }
    }
}

/// PF6917, PF5873: how little a profile leans does not say it cannot fold. A rail falling from 1
/// to 0.001 over a path of 0.1 shrinks a profile leaning by 9e-9 at up to 9990 times its size per
/// unit: a side `1 / (9e-9 * 9990) = 11122` from the path, behind its start, runs back through the
/// end's section. Beside the path a square with its far side at 12000 is refused there, and one with
/// it at 11000 builds.
///
/// Round the path a side past that distance runs back too, but outside the end's cap, each wall on its
/// own rays from the path (`scx_make::shown_clear`): built at any width. The bound takes the profile's
/// reach, its corners', all one way: it proves the walls clear up to `11122 / sqrt(2) = 7865`, and past
/// that what lies between the stations is owed ([`Owed::LeanFold`], `RailGuide::crosses_one_way`).
#[test]
fn a_wide_profile_a_hair_off_square_is_refused_where_a_rail_folds_it_beside_the_path() {
    let rail = Rail::Line {
        from: p3(0.0, 0.0, 1.0),
        to: p3(0.1, 0.0, 0.001),
    };
    let frame = railed(Rails::One(rail), RailFit::Scale);
    let n = Vec3::new(1.0, 9e-9, 0.0);
    let plane = Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap();
    let go = |r: &Region| sweep(r, &plane, &straight(0.1), &frame, Proofs::Prove);
    let integral = 0.1 * (1.0 + 0.001 + 1e-6) / 3.0;
    // its near side 6000 closer to the path than its far one, both behind the start
    let beside = |far: f64| {
        let (a, b) = (-far, 6000.0 - far);
        let c = [(-3000.0, a), (3000.0, a), (3000.0, b), (-3000.0, b)];
        let c = c.map(|(x, y)| Point2::new(x, y));
        region(
            (0..4)
                .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                .collect(),
        )
    };
    let e = go(&beside(12_000.0)).unwrap_err();
    let PathSweepCause::Make(MakeError::Refused(Refusal::Law(LawFault::SizedPast { stop }))) = e
    else {
        panic!("{e:?}");
    };
    assert_eq!(stop, Along::At(1.0));
    let (b, ..) = go(&beside(11_000.0)).unwrap();
    let ahead = -8000.0 * 9e-9;
    near(
        vol(&b),
        3.6e7 * (integral + ahead * (1.0 - 1e-6) / 2.0),
        1e-7,
        "beside",
    );
    for (h, owes) in [
        (30_000.0, true),
        (11_130.0, true),
        (11_115.0, true),
        (7_870.0, true),
        (7_860.0, false),
        (1.0, false),
    ] {
        let (b, _, owed) = go(&square(h)).unwrap();
        assert_eq!(owed.contains(&Owed::LeanFold), owes, "{h}: {owed:?}");
        if h < 30_000.0 {
            full(&b, &format!("half width {h}"));
        } else {
            // a wall meets the cap at so small an angle there that the check does not decide the pair
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let report = scx_check::check(&b, &mut plain.cx(&doc), scx_check::Scope::Full).unwrap();
            assert!(report.list.is_empty(), "{:?}", report.list);
        }
        near(vol(&b), 4.0 * h * h * integral, 1e-7, "shrunk");
    }
}

/// PF6917: a leaning profile kept upright owes what lies between its stations only where the
/// bound with the path's greatest curvature does not hold: leaning 10 degrees round a radius of
/// 5 it does, leaning 65 it does not, though nothing folds.
#[test]
fn a_leaning_profile_kept_upright_owes_nothing_where_the_bound_holds() {
    let along = Vec3::new(0.0, 1.0, 1.0).normalized().unwrap();
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Direction {
            along,
            least_sine: 1e-6,
        },
        ..Shape::PLAIN
    });
    for (lean, owes) in [(10.0, false), (65.0, true)] {
        let (_, _, owed) = sweep(
            &square(1.2),
            &leaning(lean),
            &path(&line_into_quarter()),
            &frame,
            Proofs::Prove,
        )
        .unwrap();
        assert_eq!(owed.contains(&Owed::LeanFold), owes, "{lean}: {owed:?}");
    }
}

/// The edge of `body` that passes `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let passes = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let (a, b) = (interval.min(), interval.max());
        (0..=4096).any(|i| {
            curve
                .point(a + (b - a) * f64::from(i) / 4096.0)
                .distance(at)
                < 2e-3
        })
    };
    body.edges().find(passes).unwrap().id()
}

/// PF6801, what a cut costs the next command: a square bar by two rails that turn by a little
/// half way, its walls by the angle of tangent `0.5 slope`. Under half a degree there is no cut
/// and a long edge is one; past it the bar has the walls it was drawn with, and the edge's two
/// parts are one pick. Each cut's turn is told ([`PathSwept::untold`]), to a five hundredth of
/// the limit. Rounded along the pick at 0.1, the bar loses the round's `(1 - pi / 4) r^2` along
/// the edge either way.
#[test]
fn a_long_edge_of_a_bar_by_two_rails_is_one_pick_and_rounds_cut_or_not() {
    let doc = Document::default();
    for proofs in BOTH {
        for turn in [0.1_f64, 0.3, 0.499, 0.501, 0.7] {
            let what = format!("{turn} degrees, {proofs:?}");
            let slope = 2.0 * fmath::tan(turn.to_radians());
            let (bar, made, _) = sweep(
                &square(0.5),
                &leaning(0.0),
                &straight(8.0),
                &railed(bent(slope, true), RailFit::Scale),
                proofs,
            )
            .unwrap();
            let parts = if turn < 0.5 { 1 } else { 2 };
            assert_eq!(made.untold, 0, "{what}");
            assert_eq!(bar.faces().count(), 4 * parts + 2, "{what}");
            let end = 1.0 + 4.0 * slope;
            let want = 4.0 + 4.0 * (1.0 + end + end * end) / 3.0;
            // an uncut step is rounded off within the zone, read beside the joint on a wall and
            // on the edge between two; over the walls' area that is what the volume may miss
            let zone = doc.resolution().zone().mm();
            let faces: Vec<_> = bar.faces().map(scx_brep::Face::id).collect();
            let far = (0..=16)
                .flat_map(|k| [-1.0, 1.0].map(|way| way * fmath::powi(0.5, k)))
                .chain([0.0])
                .flat_map(|d| {
                    let half = 0.5 * (1.0 + slope * d.max(0.0));
                    [p3(4.0 + d, 0.0, half), p3(4.0 + d, half, half)]
                })
                .map(|p| {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let near = closest_to_point(&bar, &faces, &[], p, &mut budget, &stop);
                    near.unwrap().unwrap().distance.mm()
                })
                .fold(0.0, f64::max);
            let rounded = if parts == 1 { zone } else { 1e-9 };
            assert!(far <= rounded, "{what}: {far:e}");
            let off = (vol(&bar) - want).abs();
            assert!(off <= rounded * 4.0 * end * 8.0, "{what}: {off:e}");
            let pick = tangent_edge_chain(
                &bar,
                &[edge_at(&bar, p3(2.0, 0.5, 0.5))],
                &[],
                ChainAngles::one(5.0_f64.to_radians()),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(pick.edges.len(), parts, "{what}");
            let asks = [BlendAsk {
                edges: pick.edges,
                size: Size::Radius(Length::from_mm(0.1)),
                section: Section::Circle,
            }];
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let round = blend_with(&bar, &asks, &BlendOptions::default(), &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .done
                .body;
            full(&round, &what);
            near(
                vol(&bar) - vol(&round),
                (1.0 - PI / 4.0) * 0.01 * 8.0,
                2e-3,
                &what,
            );
        }
    }
}

/// A rail that crosses a plane of the path at its inflection, running along the plane there, at the path's
/// start, a joint of it or its end: `x = at + 64 v^3`, `z = 3 + v`. No slope tells that crossing, its two sides
/// do, and the bar is built. Its size goes as `z` over the start's, so its volume is the integral of
/// `192 v^2 (3 + v)^2` over the start's square. The size turns upright there, a cusp the skin through the
/// stations rounds: 1.5e-3 of the volume at the most, of what `Owed::PathSkin` owes.
#[test]
fn a_bar_by_a_rail_met_at_its_inflection_is_built() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let spans = [0.0, 4.0].map(|x| [0.0, 1.0, 2.0, 3.0].map(|k| p3(x + k * 4.0 / 3.0, 0.0, 0.0)));
    for at in [0.0, 4.0, 8.0] {
        let points: Vec<Point3> = [(-8.0, -3.0), (8.0, -1.0), (-8.0, 1.0), (8.0, 3.0)]
            .map(|(x, sixths)| p3(at + x, 0.0, 3.0 + sixths / 6.0))
            .to_vec();
        let whole = |v: f64| 192.0 * v * v * v * (3.0 + v * (1.5 + 0.2 * v));
        let [from, to] = [0.0, 8.0].map(|x| fmath::cbrt((x - at) / 64.0));
        let want = (whole(to) - whole(from)) / ((3.0 + from) * (3.0 + from));
        for proofs in BOTH {
            let frame = railed(Rails::One(nurbs(3, knots.clone(), &points)), RailFit::Scale);
            let made = sweep(&square(0.5), &leaning(0.0), &path(&spans), &frame, proofs);
            let (b, ..) = made.unwrap();
            full(&b, "inflection");
            near(vol(&b), want, 1.6e-3, "inflection");
        }
    }
}
