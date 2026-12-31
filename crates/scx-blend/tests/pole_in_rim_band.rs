// Written for solidcorex. Apache-2.0.
//! A bore through a ball, tilted against the ball's axis, its rims rounded or chamfered (row PF12538,
//! issue #3225). A pole of the ball beside a rim lies in the blend's band, or on the foot's other side.
//!
//! The pole and the seam are how the ball is written, not what it is: the body is one at every tilt
//! and at every turn of the ball about its axis, and the volume is that of a figure turned about the
//! bore's axis ([`rest`]). Ball 12, bore 7: the rim is 35.685 degrees from the bore's axis, the foot
//! of a round of 1.5 on the ball 54.049, that of a chamfer of 2 45.246. Every body checks Full clean.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, PlanError, Size, TraceError, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_make::{cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const BALL: f64 = 12.0;
const BORE: f64 = 7.0;
/// The rim's angle from the bore's axis, in degrees.
const RIM: f64 = 35.685_334_712_652_06;
/// The angle of the foot of a round of 1.5 on the ball: `asin(8.5 / 10.5)`.
const FOOT: f64 = 54.049_432_380_382_22;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// How the bore and the ball stand: the bore's axis `tilt` degrees from the ball's, towards +x, and the
/// ball's seam at `seam` degrees from +x.
#[derive(Clone, Copy, Debug)]
struct Pose {
    tilt: f64,
    seam: f64,
}

/// Which rims.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Rims {
    Both,
    /// The one the bore's axis points to, or the other.
    One(bool),
}

/// What the rims get.
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// A round of 1.5.
    Round,
    /// A chamfer so far down the bore's wall and so far along the ball.
    Chamfer(f64, f64),
}

impl Cut {
    fn size(self, b: &Brep) -> Size {
        let Self::Chamfer(wall, ball) = self else {
            return Size::Radius(mm(1.5));
        };
        let bore = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        Size::Chamfer(if wall.to_bits() == ball.to_bits() {
            Chamfer::Equal(mm(wall))
        } else {
            Chamfer::Distances {
                first: mm(wall),
                second: mm(ball),
                along: b.faces().find(bore).unwrap().id(),
            }
        })
    }

    /// The volume left where `rims` are cut so.
    fn truth(self, rims: Rims) -> f64 {
        match self {
            Self::Round => rounded(rims),
            Self::Chamfer(wall, ball) => chamfered(rims, wall, ball),
        }
    }
}

fn axis(tilt: f64) -> Vec3 {
    let (s, c) = fmath::sin_cos(tilt.to_radians());
    Vec3::new(s, 0.0, c)
}

fn bored(pose: Pose, cx: &mut Cx<'_>) -> Brep {
    bored_off(pose, 0.0, cx)
}

/// The ball with the bore's axis `off` its centre, square to the axis in the plane of the tilt.
fn bored_off(pose: Pose, off: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = fmath::sin_cos(pose.seam.to_radians());
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let ball = sphere(&at, mm(BALL), cx).unwrap().body;
    let v = axis(pose.tilt);
    let from = Point3::ORIGIN + v * -20.0 + Vec3::Y.cross(v) * off;
    let from = Frame::new(from, v, Vec3::Y).unwrap();
    let bore = cylinder(&from, mm(BORE), mm(40.0), cx).unwrap().body;
    boolean(&ball, &bore, BooleanOp::Subtract, cx).unwrap().body
}

/// The ask for `rims` of `b`, in however many pieces the seams part them, `cut`.
fn rims_of(b: &Brep, tilt: f64, rims: Rims, cut: Cut) -> BlendAsk {
    let v = axis(tilt);
    let ball = |f| matches!(b.face(f).unwrap().surface(), Surface::Sphere(_));
    let edges: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let on: Vec<bool> = e.fins().map(|f| ball(f.face)).collect();
            let up = (curve.point(interval.mid()) - Point3::ORIGIN).dot(v) > 0.0;
            matches!(on[..], [a, b] if a != b) && (rims == Rims::Both || rims == Rims::One(up))
        })
        .map(scx_brep::Edge::id)
        .collect();
    BlendAsk {
        edges,
        size: cut.size(b),
        section: match cut {
            Cut::Round => Section::Circle,
            Cut::Chamfer(..) => Section::Chord,
        },
    }
}

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The volume of the ball so bored and blended, checked Full clean.
fn blended(proofs: Proofs, pose: Pose, rims: Rims, cut: Cut) -> f64 {
    let what = format!("{proofs:?}, {pose:?}, {rims:?}");
    run(proofs, |cx| {
        let b = bored(pose, cx);
        let ask = rims_of(&b, pose.tilt, rims, cut);
        let out = blend_with(&b, &[ask], &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        clean(&out.done.body, &what, cx)
    })
}

/// The volume of `b`, checked Full clean.
fn clean(b: &Brep, what: &str, cx: &mut Cx<'_>) -> f64 {
    let report = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    assert!(
        report.undecided.is_empty(),
        "{what}: {:?}",
        report.undecided
    );
    let acc = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What a blend leaves of the ball less the bore, `4/3 pi (12^2 - 7^2)^(3/2)`, where it takes the ring
/// under the ball and over `floor` from the bore's wall out to `foot` off each of `rims` rims.
fn rest(rims: Rims, foot: f64, floor: impl Fn(f64) -> f64) -> f64 {
    let square = BALL * BALL - BORE * BORE;
    let whole = 4.0 / 3.0 * core::f64::consts::PI * square * square.sqrt();
    // Simpson's rule over `w` in 0..1, `rho = BORE + (foot - BORE) w^2`: a round's root at the wall goes
    let n = 2000;
    let ring: f64 = (0..=n)
        .map(|i| {
            let w = f64::from(i) / f64::from(n);
            let rho = BORE + (foot - BORE) * w * w;
            let high = (BALL * BALL - rho * rho).sqrt() - floor(rho);
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * rho * high * 2.0 * w
        })
        .sum();
    let ring = 2.0 * core::f64::consts::PI * ring * (foot - BORE) / (3.0 * f64::from(n));
    whole - ring * if rims == Rims::Both { 2.0 } else { 1.0 }
}

/// [`rest`] of a round of 1.5: its circle's centre is 8.5 off the axis and 10.5 from the ball's.
fn rounded(rims: Rims) -> f64 {
    let high = (10.5_f64 * 10.5 - 8.5 * 8.5).sqrt();
    rest(rims, 8.5 * BALL / 10.5, |rho| {
        high + (1.5 * 1.5 - (rho - 8.5) * (rho - 8.5)).max(0.0).sqrt()
    })
}

/// [`rest`] of a chamfer `wall` down the bore and `ball` along the ball, measured on its surface.
fn chamfered(rims: Rims, wall: f64, ball: f64) -> f64 {
    let (s, c) = fmath::sin_cos(RIM.to_radians() + ball / BALL);
    let (foot, top) = (BALL * s, BALL * c);
    let low = (BALL * BALL - BORE * BORE).sqrt() - wall;
    rest(rims, foot, |rho| {
        low + (top - low) * (rho - BORE) / (foot - BORE)
    })
}

/// A sampled strip, some 60 mm^2, is known to the resolution of 1e-5 mm across it.
const WITHIN: [(Proofs, f64); 2] = [(Proofs::Prove, 2e-5), (Proofs::Sample, 6e-4)];

fn same_at(poses: &[Pose], rims: &[Rims], cut: Cut) {
    for (proofs, within) in WITHIN {
        for &pose in poses {
            for &rims in rims {
                let (v, truth) = (blended(proofs, pose, rims, cut), cut.truth(rims));
                assert!(
                    (v - truth).abs() < within,
                    "{proofs:?}, {pose:?}, {rims:?}: {v} for {truth}"
                );
            }
        }
    }
}

fn tilts(seam: f64) -> Vec<Pose> {
    let tilts = (0..=18).map(|i| f64::from(5 * i));
    tilts.map(|tilt| Pose { tilt, seam }).collect()
}

/// By hand: 3728.3998 and 3578.2084 rounded, 3804.1927 and 3729.7940 chamfered.
#[test]
fn the_hand_volumes() {
    let near = |v: f64, by_hand: f64| assert!((v - by_hand).abs() < 1e-4, "{v}");
    near(rounded(Rims::One(true)), 3728.3998);
    near(rounded(Rims::Both), 3578.2084);
    near(chamfered(Rims::One(true), 2.0, 2.0), 3804.1927);
    near(chamfered(Rims::Both, 2.0, 2.0), 3729.7940);
}

#[test]
fn both_rims_are_rounded_at_every_tilt() {
    same_at(&tilts(0.0), &[Rims::Both], Cut::Round);
}

#[test]
fn one_rim_is_rounded_at_every_tilt() {
    let rims = [Rims::One(true), Rims::One(false)];
    same_at(&tilts(0.0), &rims, Cut::Round);
}

#[test]
fn rims_are_chamfered_at_every_tilt() {
    let rims = [Rims::Both, Rims::One(true)];
    same_at(&tilts(0.0), &rims, Cut::Chamfer(2.0, 2.0));
}

/// The feet on the ball at 40.46 and 50.01 degrees: the pole at 42 is in the second band only.
#[test]
fn a_chamfer_of_two_distances_goes_over_the_pole() {
    let poses = [0.0, 42.0].map(|tilt| Pose { tilt, seam: 0.0 });
    for cut in [Cut::Chamfer(2.0, 1.0), Cut::Chamfer(1.0, 3.0)] {
        same_at(&poses, &[Rims::Both], cut);
    }
}

/// The seam runs from the pole into the rim, past it on either side, or away from it.
#[test]
fn a_rim_is_rounded_wherever_the_balls_seam_runs() {
    let seams = [0.0, 20.0, 35.128, 90.0, 122.6, 180.0, 215.0, 270.0];
    let poses = seams.map(|seam| Pose { tilt: 45.0, seam });
    let rims = [Rims::Both, Rims::One(true), Rims::One(false)];
    same_at(&poses, &rims, Cut::Round);
}

/// The pole just inside the band and just outside it, at the rim and at the foot.
#[test]
fn a_rim_is_rounded_with_the_pole_beside_either_edge_of_the_band() {
    let near = [RIM - 0.1, RIM + 0.1, FOOT - 0.1, FOOT - 0.001, FOOT + 0.1];
    let poses: Vec<Pose> = near
        .into_iter()
        .flat_map(|tilt| [0.0, 37.0, 90.0].map(|seam| Pose { tilt, seam }))
        .chain([Pose {
            tilt: 50.0,
            seam: 35.128,
        }])
        .collect();
    same_at(&poses, &[Rims::Both], Cut::Round);
}

/// The rim runs through the pole itself: its two pieces end there, in a corner of the ball's face that
/// is none of the body's.
#[test]
fn a_rim_through_the_pole_is_rounded() {
    let poses = [0.0, 37.0, 180.0].map(|seam| Pose { tilt: RIM, seam });
    same_at(&poses, &[Rims::Both, Rims::One(true)], Cut::Round);
}

/// How far the bore's axis is off the ball's centre in the tests of it.
const OFF: f64 = 2.0;

/// The largest ball that rolls round the rim of the bore [`OFF`] centre without folding over itself, by
/// the plane geometry of its centre's curve, which lies on the cylinder of `B = 7 + s` and the sphere of
/// `12 - s`: over the point of the rim farthest from the ball's centre it is `h` high, `h^2 = (12 - s)^2 -
/// (2 + B)^2`, and turns at the radius `B h / sqrt(h^2 + 2^2)`, which must be more than `s`.
fn largest_rolling() -> f64 {
    let (mut lo, mut hi) = (1.0, 1.5);
    for _ in 0..60 {
        let s = 0.5 * (lo + hi);
        let b = BORE + s;
        let h2 = (BALL - s) * (BALL - s) - (OFF + b) * (OFF + b);
        if (b * b - s * s) * h2 > s * s * OFF * OFF {
            lo = s;
        } else {
            hi = s;
        }
    }
    lo
}

/// The volume of the ball with its bore `off` centre and the one rim rounded by `size`, checked Full clean.
fn rounded_off(proofs: Proofs, off: f64, tilt: f64, size: f64) -> Result<f64, Box<InsertError>> {
    run(proofs, |cx| {
        let b = bored_off(Pose { tilt, seam: 0.0 }, off, cx);
        let mut ask = rims_of(&b, tilt, Rims::One(true), Cut::Round);
        ask.size = Size::Radius(mm(size));
        let what = format!("{proofs:?}, off {off}, {tilt} degrees, {size}");
        blend_with(&b, &[ask], &BlendOptions::default(), cx)
            .map(|out| clean(&out.done.body, &what, cx))
            .map_err(Box::new)
    })
}

/// A bore off the ball's centre, its rim rounded near the largest ball that rolls round it: past that the
/// ball folds over itself over a tenth of a millimetre of the rim, and is refused by that name and with
/// a size that fits, wherever the ball's pole is: in the bore at 0 degrees, in the band beside the fold at 78,
/// where no section is found from the rim's own points. At 1.5
/// itself the centre's curve has a corner.
#[test]
fn a_ball_that_folds_beside_the_pole_is_refused_by_name() {
    let most = largest_rolling();
    assert!((most - 1.496_949_35).abs() < 1e-7, "{most}");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (off, tilt) in [
            (OFF, 0.0),
            (OFF, 78.0),
            (OFF, 85.0),
            (-OFF, 78.0),
            (-OFF, 85.0),
        ] {
            for size in [most + 1e-4, 1.499, 1.4999] {
                let got = rounded_off(proofs, off, tilt, size);
                let named = got.as_ref().err().map(|e| &**e);
                let Some(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::BallFolds { radius, fits, .. },
                    ..
                })) = named
                else {
                    panic!("{proofs:?}, off {off}, {tilt} degrees, {size}: {got:?}");
                };
                assert!((radius - size).abs() < 1e-12);
                let what = format!("{proofs:?} {off} {tilt} {size}");
                let fits = fits.unwrap_or_else(|| panic!("{what}: no size"));
                // one that fits, and hardly less than the largest that does
                assert!(fits > most - 2e-3 && fits < most + 1e-7, "{what}: {fits}");
            }
            // the centre's curve has a corner, or as good as one: no march may get there
            for size in [1.499_999, 1.5] {
                let got = rounded_off(proofs, off, tilt, size);
                assert!(got.is_err(), "off {off}, {tilt} degrees, {size}: {got:?}");
            }
        }
    }
}

/// Short of that ball the round is clean, with one volume wherever the pole is.
#[test]
fn a_ball_that_just_rolls_beside_the_pole_builds() {
    let near = largest_rolling() - 1e-4;
    let there = [1.35, near].map(|size| rounded_off(Proofs::Sample, OFF, 0.0, size).unwrap());
    for (proofs, off, size, there) in [
        (Proofs::Prove, OFF, 1.35, there[0]),
        (Proofs::Sample, OFF, near, there[1]),
        (Proofs::Sample, -OFF, near, there[1]),
    ] {
        let v = rounded_off(proofs, off, 78.0, size).unwrap();
        // a sampled round's net is as near its ball as 1e-5 mm over some 300 mm^2
        assert!((v - there).abs() < 1e-4, "{proofs:?} {off} {size}: {v}");
    }
}

/// The pole in the band: a balance too short says so, wherever it ends, and is never told as a seam
/// that is not decided. A stop is told as one.
#[test]
fn a_short_balance_with_the_pole_in_the_band_is_told_as_one() {
    let doc = Document::default();
    for seam in [0.0, 90.0] {
        let pose = Pose { tilt: 45.0, seam };
        let run = |body: Option<&Brep>, limit: u64, stop: &Stop| {
            let settings = Settings::new()
                .with_proofs(Proofs::Sample)
                .with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let Some(b) = body else {
                return Ok((bored(pose, &mut cx), 0));
            };
            let ask = [rims_of(b, pose.tilt, Rims::Both, Cut::Round)];
            blend_with(b, &ask, &BlendOptions::default(), &mut cx)
                .map(|b| (b.done.body, b.done.report.work))
                .map_err(|e| e.kind())
        };
        let go = Stop::new();
        let (body, _) = run(None, u64::MAX, &go).unwrap();
        let (_, work) = run(Some(&body), u64::MAX, &go).unwrap();
        for k in 0..12 {
            let short = run(Some(&body), work * k / 12, &go).map(|b| b.1);
            assert_eq!(short, Err(ErrorKind::Exhausted), "{k} of 12 of {work}");
        }
        let stop = Stop::new();
        stop.set();
        let stopped = run(Some(&body), u64::MAX, &stop).map(|b| b.1);
        assert_eq!(stopped, Err(ErrorKind::Cancelled));
    }
}
