// Written for solidcorex. Apache-2.0.
//! The skin's bound on the tangent's projection (PF5873).

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftError, LoftRules, loft};
use scx_make::{MakeError, PathFrame, Shape, Spread};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::rational::scale_by_pow2;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

use super::{
    Across, PAID_AT_ONCE, PathSweepCause, Placed, Walk, entered, fit_holds, least_along, opened,
    paid, sections, span_least_along, span_least_sine, sweep_point_path, used_part,
};
use crate::error::Caused;
use crate::point_path::{PathPiece, PointPath};
use crate::space_path::{PathSeg, SpaceBezier};

/// t2 zzIC's quadratic: points 1e12 out along x, rising 0.001 and 0.0018 in z, the last of
/// weight 0.9. Its first and last points' quotients round to the same x, losing a difference
/// of -2.467e-5; read from the quotients the bound was 0.9999999999999991 along z, above the
/// tangent's own 0.99985631 at the start (`SpaceBezier::derivative`) and 0.99969579 in
/// exact rationals. Enclosed before it is normalised, the bound stays at or under both.
#[test]
fn a_span_s_bound_holds_where_its_quotients_round_together() {
    let ctrl = [
        [1e12, 0.0, 0.0, 1.0],
        [1e12, 0.0, 0.001, 1.0],
        [9e11, 0.0, 0.0018, 0.9],
    ];
    let low = span_least_along(&ctrl, Vec3::Z);
    assert!(low <= 0.999_695_794_382_871_7, "{low}");
    let span = SpaceBezier::new(&ctrl).unwrap();
    for x in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let t = span.derivative(x).unwrap().normalized().unwrap();
        assert!(low <= t.as_vec().dot(Vec3::Z), "{low} at {x}");
    }
}

/// A cubic rising along z with every control difference leaning toward it keeps a positive
/// bound, under each tangent's projection. One with a control point back down, whose
/// tangent still rises everywhere (`z'` a positive quadratic), is resolved by its halves
/// (PF5873 round 3b), under its tangents too; one whose tangent turns down declines.
#[test]
fn a_span_s_bound_reads_its_control_differences() {
    let under_tangents = |ctrl: &[[f64; 4]], low: f64| {
        let span = SpaceBezier::new(ctrl).unwrap();
        for i in 0..=64 {
            let x = f64::from(i) / 64.0;
            let t = span.derivative(x).unwrap().normalized().unwrap();
            assert!(low <= t.as_vec().dot(Vec3::Z), "{low} at {x}");
        }
    };
    let up = [
        [0.0, 0.0, 0.0, 1.0],
        [1.0, 0.0, 3.0, 1.0],
        [2.0, 0.0, 6.0, 1.0],
        [2.0, 1.0, 10.0, 1.0],
    ];
    let low = span_least_along(&up, Vec3::Z);
    assert!(low > 0.8, "{low}");
    under_tangents(&up, low);
    let back = [
        [0.0, 0.0, 0.0, 1.0],
        [1.0, 0.0, 3.0, 1.0],
        [2.0, 0.0, 2.0, 1.0],
        [2.0, 1.0, 10.0, 1.0],
    ];
    let low = span_least_along(&back, Vec3::Z);
    assert!(low > 0.0, "{low}");
    under_tangents(&back, low);
    let down = [
        [0.0, 0.0, 0.0, 1.0],
        [1.0, 0.0, 3.0, 1.0],
        [2.0, 0.0, -3.0, 1.0],
        [3.0, 0.0, 0.0, 1.0],
    ];
    assert_eq!(span_least_along(&down, Vec3::Z), -1.0);
}

/// The least sine `|t x a|` over a span, read directly (PF5873, t2 zzIX). A cubic in the
/// `xz` plane read across it (`a = y`, square to every tangent) is bounded near 1, under 1;
/// read along z, which its start tangent holds, no bound (0). t2's quadratic `(0, 0, 0)`,
/// `(5, 4e-10, 5)`, `(10, 1e-9, 10)` against `(1, 0, 1) / sqrt 2` leans 5.66e-11 off it at
/// its start: read through the cosine the bound was 0.9999999999968453 on `|t . a|`, below
/// the tangent's 0.9999999999999998. Read as a sine it stays positive and under every
/// tangent's sine.
#[test]
fn a_span_s_least_sine_to_a_direction_is_bounded() {
    let sines = |ctrl: &[[f64; 4]], a: Vec3| -> Vec<f64> {
        let span = SpaceBezier::new(ctrl).unwrap();
        (0..=64)
            .map(|i| {
                let t = span
                    .derivative(f64::from(i) / 64.0)
                    .unwrap()
                    .normalized()
                    .unwrap();
                t.as_vec().cross(a).length()
            })
            .collect()
    };
    let cubic = [
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 5.0, 1.0],
        [1.0, 0.0, 10.0, 1.0],
        [4.0, 0.0, 14.0, 1.0],
    ];
    let across = span_least_sine(&cubic, Vec3::Y);
    assert!(across > 0.9 && across <= 1.0, "{across}");
    assert_eq!(span_least_sine(&cubic, Vec3::Z), 0.0);
    let y = 0.4 * 1e-9;
    let near = [
        [0.0, 0.0, 0.0, 1.0],
        [5.0, y, 5.0, 1.0],
        [10.0, 1e-9, 10.0, 1.0],
    ];
    let a = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap().as_vec();
    let low = span_least_sine(&near, a);
    let truth = sines(&near, a);
    assert!(low > 0.0, "{low}");
    for (i, t) in truth.iter().enumerate() {
        assert!(low <= *t, "{low} over {t} at {i}");
    }
    // the derivative's own sine here is near 5.66e-11 (to its rounding)
    assert!(
        truth
            .first()
            .is_some_and(|t| (t - 5.656_854e-11).abs() < 1e-15),
        "{truth:?}"
    );
}

/// t2 zzIM's quadratic `(t^2, 0, 4 t)` with every weight `w = 2^-269`: its last tangent
/// leans to `2 / sqrt 5` along z, but the last pair's difference `(w^2, 0, 2 w^2)` squared
/// fell below the normal range in its first part, so its length was read as `2 w^2` and the
/// bound as 0.9999999999999979. Taken to a common power of two first, the bound stays at or
/// under every tangent's projection, for every common weight; the path's read too.
#[test]
fn a_span_s_bound_holds_under_a_common_weight() {
    for w in [
        1.0,
        scale_by_pow2(1.0, -269),
        scale_by_pow2(1.0, -268),
        scale_by_pow2(1.0, -530),
        scale_by_pow2(1.0, 500),
    ] {
        let ctrl = [
            [0.0, 0.0, 0.0, w],
            [0.0, 0.0, 2.0 * w, w],
            [w, 0.0, 4.0 * w, w],
        ];
        let low = span_least_along(&ctrl, Vec3::Z);
        assert!(low > 0.8 && low <= 0.894_427_190_999_915_9, "{w:e}: {low}");
        // the curve's own tangent `(2 x, 0, 4)` (the span's derivative leaves the range at
        // the least weights)
        for i in 0..=8 {
            let x = f64::from(i) / 8.0;
            let along = 4.0 / scx_num::fmath::hypot(2.0 * x, 4.0);
            assert!(low <= along, "{w:e}: {low} at {x}");
        }
        let span = SpaceBezier::new(&ctrl).unwrap();
        let read = least_along(&[PathSeg::Bezier(span)], Vec3::Z).unwrap();
        assert!(read <= 0.894_427_190_999_915_9, "{w:e}: {read}");
    }
}

/// An arc of a whole turn or more reads its sinusoid's least (t2 zzIM): at an angle of
/// `-2^56` the half-turn walk from its first turning point did not move it on. A unit circle
/// about z read along `(1, 0, 1) / sqrt 2` leans back to `-1 / sqrt 2`, for a huge angle, a
/// whole turn and under one.
#[test]
fn an_arc_s_bound_needs_no_walk_round_its_turns() {
    let d = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap().as_vec();
    let least = -core::f64::consts::FRAC_1_SQRT_2;
    for angle in [
        -(scale_by_pow2(1.0, 56)),
        scale_by_pow2(1.0, 56),
        core::f64::consts::TAU,
        6.0,
        -6.0,
    ] {
        let arc = PathSeg::Arc {
            a: Point3::new(1.0, 0.0, 0.0),
            centre: Point3::ORIGIN,
            axis: Vec3::Z,
            angle,
        };
        let read = least_along(&[arc], d).unwrap();
        assert!(read <= least && read >= least - 1e-12, "{angle}: {read}");
    }
}

/// A helix's bound (main's helix segment, met on the rebase): the unit helix about z rising
/// `1/2` a radian has the tangent `(-sin phi, cos phi, 1/2) / h`, `h = hypot(1, 1/2)`. Along
/// z it is `1 / (2 h)` all along; along y its least over `[0, 3]` is `cos 3 / h`, and over a
/// whole turn `-1 / h`; turned the other way (`angle < 0`) along z it is `-1 / (2 h)`.
#[test]
fn a_helix_s_bound_is_its_sinusoid_and_its_rise() {
    let h = 1.25_f64.sqrt();
    let helix = |angle: f64| PathSeg::Helix {
        a: Point3::new(1.0, 0.0, 0.0),
        centre: Point3::ORIGIN,
        axis: Vec3::Z,
        angle,
        rise: 0.5,
    };
    for (angle, d, least) in [
        (3.0, Vec3::Z, 0.5 / h),
        (3.0, Vec3::Y, scx_num::fmath::cos(3.0) / h),
        (7.0, Vec3::Y, -1.0 / h),
        (-3.0, Vec3::Z, -0.5 / h),
    ] {
        let read = least_along(&[helix(angle)], d).unwrap();
        assert!(
            read <= least && read >= least - 1e-12,
            "{angle} {d:?}: {read} vs {least}"
        );
    }
}

/// The helix about the axis `(1, 1, 0)` through `(C, C, 0)` from `(0, 0, 1)`, turning
/// `angle` and rising `rise` a radian: one helix for every `C` (the centre slides along its
/// own axis).
fn tilted_helix(centre: f64, angle: f64, rise: f64) -> PathSeg {
    PathSeg::Helix {
        a: Point3::new(0.0, 0.0, 1.0),
        centre: Point3::new(centre, centre, 0.0),
        axis: Vec3::new(1.0, 1.0, 0.0),
        angle,
        rise,
    }
}

/// [`tilted_helix`]'s unit tangent at `phi` (`0` to `angle`) in closed form: with `k = (1, 1,
/// 0) / sqrt 2` and `r0 = (0, 0, 1)`, `k x r0 = (1, -1, 0) / sqrt 2` and `k x (k x r0) =
/// -r0`, so `t = sign(angle) (cos phi (k x r0) - sin phi r0 + rise k) / hypot(1, rise)`.
fn tilted_tangent(phi: f64, angle: f64, rise: f64) -> Vec3 {
    let (sp, cp) = scx_num::fmath::sin_cos(phi);
    let q = core::f64::consts::FRAC_1_SQRT_2;
    let s = if angle < 0.0 { -1.0 } else { 1.0 };
    let h = (1.0 + rise * rise).sqrt();
    Vec3::new(cp * q + rise * q, -cp * q + rise * q, -sp) * (s / h)
}

/// t2 zzJQ: the reduction of `k x (k x r0)` to `-r0` took `r0 = w - k (k . w)` as square to
/// `k`; on a tilted axis its rounded part along `k` grows with the centre's distance, and the
/// bound against the start tangent `x` of the helix turning `pi / 2` rising 1 a radian (`t .
/// x = (1 + cos phi) / 2`, least 1/2) read 0.5000000000823172 at `C = 1e6` (0.50000000000016
/// at 1000). Read off the evaluator's crosses less their reach, every `C`, both turns and
/// both rises stay at or under the least of the closed form's samples (ends included), and
/// within `1e-12 + 1e-13 C` of it (the reach `gamma(64) |w|` grows with `C`: about 2e-5 at
/// `C = 1e9`).
#[test]
fn a_helix_s_bound_holds_on_a_tilted_axis_however_far_its_centre() {
    let quarter = core::f64::consts::FRAC_PI_2;
    for (angle, rise) in [
        (quarter, 1.0),
        (-quarter, 1.0),
        (quarter, -1.0),
        (-quarter, -1.0),
    ] {
        let d = tilted_tangent(0.0, angle, rise);
        let truth = (0..=2000)
            .map(|i| {
                let phi = angle * f64::from(i) / 2000.0;
                tilted_tangent(phi, angle, rise).dot(d)
            })
            .fold(f64::INFINITY, f64::min);
        for centre in [0.0, 16.0, 1000.0, 1e6, 1e9] {
            let read = least_along(&[tilted_helix(centre, angle, rise)], d).unwrap();
            assert!(
                read <= truth && read >= truth - (1e-12 + 1e-13 * centre),
                "{angle} {rise} at {centre}: {read} vs {truth}"
            );
        }
    }
    let read = least_along(&[tilted_helix(1e6, quarter, 1.0)], Vec3::X).unwrap();
    assert!(read <= 0.5, "{read}");
}

/// t2 zzJQ's margin: a Parallel profile facing `(1, 0, 1/4)` (least crossing 0.1, no twist,
/// end scale 5) of reach `(2 - 1/sqrt 2 + 1e-10) L / 4` along [`tilted_helix`] turning `pi /
/// 2` rising 1 a radian (`L = pi / sqrt 2`), the least `t . t0` and `t . facing` read by
/// [`least_along`]: refused `Crossing` at `C = 0`, and at `C = 1e6` it was let through
/// (`Ok(8.7e10)`, the facing's bound 0.31357266501001646 above its endpoint's
/// 0.3135726649301571). Refused at every `C`.
#[test]
fn a_helix_s_margin_holds_on_a_tilted_axis_however_far_its_centre() {
    let quarter = core::f64::consts::FRAC_PI_2;
    let n = Vec3::new(1.0, 0.0, 0.25).normalized().unwrap().as_vec();
    let length = core::f64::consts::PI * core::f64::consts::FRAC_1_SQRT_2;
    let r = (2.0 - core::f64::consts::FRAC_1_SQRT_2 + 1e-10) * length / 4.0;
    let shape = Shape {
        orientation: scx_make::Orientation::Parallel {
            least_crossing: 0.1,
        },
        twist: 0.0,
        end_scale: 5.0,
    };
    for centre in [0.0, 16.0, 1000.0, 1e6] {
        let segs = [tilted_helix(centre, quarter, 1.0)];
        let along = least_along(&segs, Vec3::X).unwrap();
        let across = least_along(&segs, n).unwrap();
        let lean = scx_make::law_lean(n, Vec3::X, &shape, r, length, (0.0, along, across));
        assert!(
            matches!(
                lean,
                Err(MakeError::Refused(scx_make::Refusal::Law(
                    scx_make::LawFault::Crossing { .. }
                )))
            ),
            "{centre}: {lean:?} ({along}, {across})"
        );
    }
}

/// t2 zzKF: the slack was not a quotient of lengths (`size * eh` for `size / h * eh`), so a
/// turn read the same at every size was not: [`tilted_helix`] at `C = 1e6` scaled by `S`
/// (start `(0, 0, S)`, centre `(C S, C S, 0)`, rise `S` a radian) read 0.4999999799 against
/// `x` at `S = 1` and -0.5049 at `S = 1e8`, where a Parallel profile facing `(1, 0, 1/4)`
/// (reach `0.1 S`, least crossing 0.1, twist 0.05, end scale 5, length `pi S / sqrt 2`) was
/// let through at one size and refused `Crossing` at the other. Both sizes now read the
/// same, within `1e-6` under the least 1/2, and are let through alike.
#[test]
fn a_helix_s_bound_is_the_same_at_every_size() {
    let n = Vec3::new(1.0, 0.0, 0.25).normalized().unwrap().as_vec();
    let shape = Shape {
        orientation: scx_make::Orientation::Parallel {
            least_crossing: 0.1,
        },
        twist: 0.05,
        end_scale: 5.0,
    };
    let read = |size: f64| {
        let seg = PathSeg::Helix {
            a: Point3::new(0.0, 0.0, size),
            centre: Point3::new(1e6 * size, 1e6 * size, 0.0),
            axis: Vec3::new(1.0, 1.0, 0.0),
            angle: core::f64::consts::FRAC_PI_2,
            rise: size,
        };
        let along = least_along(&[seg], Vec3::X).unwrap();
        let across = least_along(&[seg], n).unwrap();
        let length = core::f64::consts::PI * core::f64::consts::FRAC_1_SQRT_2 * size;
        let lean = scx_make::law_lean(n, Vec3::X, &shape, 0.1 * size, length, (0.0, along, across));
        (along, lean)
    };
    let (small, at_small) = read(1.0);
    let (large, at_large) = read(1e8);
    for (s, at) in [(small, &at_small), (large, &at_large)] {
        assert!((0.5 - 1e-6..=0.5).contains(&s), "{s}");
        assert!(at.is_ok(), "{s}: {at:?}");
    }
    assert!((small - large).abs() < 1e-12, "{small} vs {large}");
}

/// `n` cubics end to end on XY, each running on smoothly from the one before, by steps up and down
/// of three heights: the curvature jumps at the joints.
fn waves(n: u32) -> Vec<PathSeg> {
    let mut y = 0.0;
    (0..n)
        .map(|i| {
            let x = 3.0 * f64::from(i);
            let up = 0.05 * f64::from(1 + i % 3) * if i % 2 == 0 { 1.0 } else { -1.0 };
            let at = |j: f64, y: f64| Point3::new(x + j, y, 0.0);
            let c = [at(0.0, y), at(1.0, y), at(2.0, y + up), at(3.0, y + up)];
            y += up;
            PathSeg::Bezier(SpaceBezier::cubic(c).unwrap())
        })
        .collect()
}

fn exhausted<T>(r: &Result<T, PathSweepCause>) -> bool {
    matches!(
        r,
        Err(PathSweepCause::Make(MakeError::Loft(LoftError::Exhausted(
            _
        ))))
    )
}

fn stopped<T>(r: &Result<T, PathSweepCause>) -> bool {
    matches!(r, Err(PathSweepCause::Make(MakeError::Stopped(_))))
}

/// The motions of the sections along many smooth cubics are read in one pass over the path: a unit
/// for each section and for each cubic gone past, on either count. Each is the one a search from
/// the path's start finds, at a joint both its sides. A grant one short, and a stop that comes on
/// the way, end it.
#[test]
fn the_motions_along_many_cubics_are_one_pass() {
    let across = Across {
        normal: Vec3::Z,
        sides: [0.5, 0.5],
        spread: Spread {
            x: Vec3::Y,
            y: Vec3::Z,
            lo: [-0.5; 2],
            hi: [0.5; 2],
        },
    };
    for n in [400_u32, 800] {
        let segs = waves(n);
        let walk = Walk::new(&segs, Resolution::DEFAULT, 1.0).unwrap();
        assert!(walk.corners.is_empty() && !walk.closed);
        let joints = walk.joints();
        let mut at = vec![0.0];
        for &u in joints.iter().chain(&[1.0]) {
            let from = *at.last().unwrap();
            at.extend([0.5 * (from + u), u]);
        }
        let run: Vec<Placed> = at
            .iter()
            .map(|&u| Placed {
                origin: Point3::ORIGIN,
                x: Vec3::Y,
                y: Vec3::Z,
                u,
                along: walk.at(u).unwrap().1,
            })
            .collect();
        let mut whole = Budget::unlimited();
        let made = walk
            .motions(&run, &across, &mut whole, &Stop::new())
            .unwrap();
        assert_eq!(whole.used(), run.len() as u64 + 2 * (u64::from(n) - 1));
        let mut jumps = 0;
        for (p, m) in run.iter().zip(&made) {
            assert_eq!(m.at, p.u);
            assert!(m.about.distance(walk.at(p.u).unwrap().0) < 1e-9, "{}", p.u);
            let sides = walk.sides_at(p.u, &joints).unwrap();
            let turn = sides.map(|(t, bend)| t.cross(bend.k) * walk.total);
            if m.sides[0] == m.sides[1] {
                let mean = (turn[0] + turn[1]) * 0.5;
                assert!((m.sides[0].1 - mean).length() <= 1e-9 * walk.total);
            } else {
                jumps += 1;
                assert_eq!(m.sides.map(|(_, w)| w), turn, "{}", p.u);
            }
        }
        assert!(jumps > run.len() / 4, "{jumps}");

        let mut short = Budget::new(whole.used() - 1);
        assert!(exhausted(&walk.motions(
            &run,
            &across,
            &mut short,
            &Stop::new()
        )));
        let stop = Stop::new();
        std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(5));
                stop.set();
            });
            // over and over until the stop comes, wherever in the pass that is
            let ended = loop {
                let r = walk.motions(&run, &across, &mut Budget::unlimited(), &stop);
                if r.is_err() {
                    break r;
                }
            };
            assert!(stopped(&ended));
        });
    }
}

/// A long spline is paid for before the part its edge uses is cut out of it: a grant that ends
/// before that, and a stop, leave it whole.
#[test]
fn a_long_edge_is_paid_for_before_it_is_cut() {
    let points: Vec<[f64; 3]> = (0..5000).map(|i| [f64::from(i), 0.0, 0.0]).collect();
    let inner = (1..4997).map(f64::from);
    let knots = [0.0; 4].into_iter().chain(inner).chain([4997.0; 4]);
    let c = NurbsCurve::new(KnotVector::new(3, knots.collect()).unwrap(), points, None).unwrap();
    let cost = 5000 + 5004;
    let part = Extent1d::new(10.5, 4000.5).unwrap();
    for limit in [0, 1, 255, 256, 5000, cost - 1] {
        let mut budget = Budget::new(limit);
        assert!(
            exhausted(&used_part(&c, part, &mut budget, &Stop::new())),
            "{limit}"
        );
        assert!(budget.used() <= limit + PAID_AT_ONCE as u64, "{budget:?}");
    }
    let mut enough = Budget::new(cost);
    let used = used_part(&c, part, &mut enough, &Stop::new())
        .unwrap()
        .unwrap();
    assert_eq!((used.domain().min(), used.domain().max()), (10.5, 4000.5));
    assert_eq!(enough.used(), cost);
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    assert!(stopped(&used_part(&c, part, &mut budget, &stop)));
    assert_eq!(budget.used(), 0);
}

/// The reading of the built walls ends within a block of its grant wherever the grant does: at an
/// edge, before its curve is cut, at a face, among a wall's knots.
#[test]
fn the_reading_of_the_walls_is_paid_as_it_goes() {
    let corner =
        [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(corner[i], corner[(i + 1) % 4]));
    let region = Region::new(sides.collect(), vec![], Resolution::DEFAULT).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(waves(12))],
    };
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let frame = PathFrame::Shaped(Shape::PLAIN);
    let made = sweep_point_path(
        &region,
        &plane,
        &path,
        &frame,
        &mut cx,
        &mut Budget::unlimited(),
    );
    let body: Brep = made.unwrap().body;
    let mut whole = Budget::unlimited();
    assert!(fit_holds(&body, doc.resolution(), &mut whole, &stop).unwrap());
    for part in 0..128 {
        let limit = whole.used() * part / 128;
        let mut budget = Budget::new(limit);
        let r = fit_holds(&body, doc.resolution(), &mut budget, &stop);
        let shape = matches!(
            r,
            Err(PathSweepCause::Bend(scx_curve::PropertyError::Exhausted(_)))
        );
        assert!(exhausted(&r) || shape, "{limit}");
        assert!(
            budget.used() <= limit + PAID_AT_ONCE as u64,
            "{limit}: {budget:?}"
        );
    }
    stop.set();
    let mut budget = Budget::unlimited();
    assert!(stopped(&fit_holds(
        &body,
        doc.resolution(),
        &mut budget,
        &stop
    )));
    assert_eq!(budget.used(), 0);
}

/// A regular polygon of `n` sides of the circumradius 10.
fn polygon(n: usize) -> Vec<Segment> {
    let at = |i: usize| {
        let turn = core::f64::consts::TAU * (i % n) as f64 / n as f64;
        let (s, c) = scx_num::fmath::sin_cos(turn);
        Point2::new(10.0 * c, 10.0 * s)
    };
    (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect()
}

/// `count` sections a millimetre apart up Z.
fn stack(count: usize) -> Vec<Placed> {
    let up = |i: usize| Placed {
        origin: Point3::new(0.0, 0.0, i as f64),
        x: Vec3::X,
        y: Vec3::Y,
        u: i as f64 / count as f64,
        along: Vec3::Z,
    };
    (0..count).map(up).collect()
}

/// What a step was asked: how often it asked, on `grant` units and with the stop set at ask `last`.
fn asked<T>(
    (grant, last): (u64, usize),
    step: impl FnOnce(super::Pay<'_>) -> Result<T, PathSweepCause>,
) -> (Result<T, ErrorKind>, usize, u64) {
    let (mut budget, stop, mut asks) = (Budget::new(grant), Stop::new(), 0);
    let made = step(&mut |units| {
        asks += 1;
        if asks > last {
            stop.set();
        }
        paid(units, &mut budget, &stop)
    });
    (made.map_err(|e| e.kind()), asks, budget.used())
}

/// The sections of a shrinking end are made one by one, each paid for before it, and its segments a
/// block at a time: where the grant ends or the stop comes no further section is begun.
#[test]
fn a_section_is_paid_for_before_it_is_made() {
    let (sides, count) = (PAID_AT_ONCE + 44, 5);
    let (outline, run) = (polygon(sides), stack(count));
    let read = |limits: (u64, usize)| {
        let mut begun = 0;
        let run = run.iter().inspect(|_| begun += 1);
        let (made, asks, used) = asked(limits, |pay| sections(&outline, run, None, pay));
        (made.map(|s| s.len()), asks, used, begun)
    };
    let all = (count * (1 + sides)) as u64;
    // the section itself and two blocks of its sides
    assert_eq!(
        read((u64::MAX, usize::MAX)),
        (Ok(count), 3 * count, all, count)
    );
    // a grant spent just before the map, one spent by the first section, and one a unit short
    let one = 1 + sides as u64;
    for (grant, begun) in [(0, 1), (one, 2), (all - 1, count)] {
        let (made, _, _, at) = read((grant, usize::MAX));
        assert_eq!((made, at), (Err(ErrorKind::Exhausted), begun), "{grant}");
    }
    for last in 0..3 * count {
        let (made, asks, _, begun) = read((u64::MAX, last));
        assert_eq!(
            (made, asks, begun),
            (Err(ErrorKind::Cancelled), last + 1, last / 3 + 1)
        );
    }
}

/// Taking the caps off is paid for by the body, before each step that goes over it: a stop and a grant
/// that end after the first body leave the second one alone.
#[test]
fn a_second_wall_is_not_opened_past_a_stop() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let outline = polygon(6);
    let placed = sections(&outline, &stack(3), None, &mut |_| Ok(())).unwrap();
    let made = loft(&placed, &Loft::new(LoftRules::as_saved()), &mut cx).unwrap();
    assert_eq!(made.body.faces().len(), 8);
    let walls = [(made.clone(), [true, false]), (made, [false, true])];
    let open = |limits: (u64, usize)| {
        let (made, asks, used) = asked(limits, |pay| opened(&walls, doc, pay));
        let faces = made.map(|w| w.iter().map(|b| b.faces().len()).collect::<Vec<_>>());
        (faces, asks, used)
    };
    let (faces, asks, all) = open((u64::MAX, usize::MAX));
    assert_eq!((faces, asks), (Ok(vec![7, 7]), 6));
    // 8 faces, 18 edges and 12 corners at least
    assert!(all >= 6 * 38, "{all}");
    for last in 0..6 {
        let (faces, asks, _) = open((u64::MAX, last));
        assert_eq!((faces, asks), (Err(ErrorKind::Cancelled), last + 1));
    }
    let (faces, asks, _) = open((all / 2, usize::MAX));
    assert_eq!((faces, asks), (Err(ErrorKind::Exhausted), 4));
}

/// The path's list is paid for by its length before it is gone over, and then its pieces a block at a
/// time, empty ones too.
#[test]
fn a_long_list_of_pieces_is_paid_for_before_it_is_read() {
    let (blocks, sides) = (16, 16);
    let mut pieces = vec![PathPiece::Exact(Vec::new()); blocks * PAID_AT_ONCE - 1];
    pieces.push(PathPiece::Polyline(vec![Point3::ORIGIN; 5]));
    let list = (1 + sides + pieces.len()) as u64;
    let path = PointPath { pieces };
    let read = |limits: (u64, usize)| asked(limits, |pay| entered(&path, sides, pay));
    let all = list + blocks as u64 + 5;
    assert_eq!(read((u64::MAX, usize::MAX)), (Ok(()), 1 + blocks, all));
    // a grant that does not pay for the list, and one that pays for it and no block
    for (grant, asks) in [
        (0, 1),
        (19, 1),
        (list - 1, 1),
        (list, 2),
        (all - 1, 1 + blocks),
    ] {
        let (made, at, _) = read((grant, usize::MAX));
        assert_eq!((made, at), (Err(ErrorKind::Exhausted), asks), "{grant}");
    }
    for last in 0..=blocks {
        let (made, asks, used) = read((u64::MAX, last));
        assert_eq!((made, asks), (Err(ErrorKind::Cancelled), last + 1));
        assert!(last > 0 || used == 0);
    }
}
