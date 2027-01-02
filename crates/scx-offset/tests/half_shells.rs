// Written for solidcorex. Apache-2.0.
//! A ball and a cone cut in half through their axis, the flat opened and the rest hollowed, at many
//! places and turned many ways (issue 3982). Moving a body or turning it doesn't change what is left
//! of it.
//!
//! The flat's outline ends on the ball's poles and on the cone's tip. The image of such an edge on the
//! round wall ends there but for a rounding, and past a pole or a tip the wall's normal points the
//! other way. Read there, a half circle was taken for the other half: with both halves taken so the
//! new body was wound the wrong way and refused (`FacesUndecided`, `Enclosure`), with one of them it
//! came out by a second way. A half cone's straight edge was turned round and vanished
//! (`EdgeVanishes`).
//!
//! **The truth.** The hollow of a half ball of radius 5 is the half ball of radius `5 - t` about the
//! same centre. A cone's walls moved in by `t` all keep to the ball inscribed in it, of radius `r`, so
//! its hollow is the cone made smaller about that ball's centre by `1 - t / r`. The base of radius 5
//! and the height of 12 have the slant 13, and `r = 5 * 12 / (5 + 13) = 10 / 3`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_base::hash::Rng;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, FirstUses};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::sin_cos;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::Surface;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

#[derive(Clone, Copy, Debug)]
enum Round {
    Ball,
    Cone,
}

impl Round {
    /// The solid about the x axis, its seam `seam` degrees from +y toward +z.
    fn solid(self, seam: f64) -> Brep {
        // the quarter turns exact, as a model has them
        let (s, c) = match seam {
            0.0 => (0.0, 1.0),
            90.0 => (1.0, 0.0),
            180.0 => (0.0, -1.0),
            270.0 => (-1.0, 0.0),
            _ => sin_cos(seam.to_radians()),
        };
        let on = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::new(0.0, c, s)).unwrap();
        with(Proofs::Prove, |cx| match self {
            Self::Ball => scx_make::sphere(&on, mm(5.0), cx).unwrap().body,
            Self::Cone => {
                let radii = [mm(5.0), mm(0.0)];
                scx_make::cone(&on, radii, mm(12.0), cx).unwrap().body
            }
        })
    }

    /// The volume of the half with a wall of `t` and no lid.
    fn left(self, t: f64) -> f64 {
        let (half, inner) = match self {
            Self::Ball => (PI * 250.0 / 3.0, 1.0 - t / 5.0),
            Self::Cone => (PI * 50.0, 1.0 - 0.3 * t),
        };
        half * (1.0 - inner * inner * inner)
    }
}

fn moved(body: &Brep, to: &Affine) -> Brep {
    let doc = Document::default();
    let mut draft = body.clone().into_draft();
    draft.transform(to, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The round solid and a box over all of its half above z = 0, both moved by `to`, and the first less
/// the second, with the flat face the cut leaves.
fn halved(round: Round, seam: f64, to: &Affine) -> (Brep, FaceId) {
    let corner = Frame::new(Point3::new(-13.0, -13.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let upper = with(Proofs::Prove, |cx| {
        let sides = [26.0, 26.0, 13.0].map(mm);
        scx_make::block(&corner, sides, cx).unwrap().body
    });
    let (solid, upper) = (moved(&round.solid(seam), to), moved(&upper, to));
    let half = with(Proofs::Prove, |cx| {
        boolean(&solid, &upper, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let up = to.apply_vec(Vec3::Z);
    let flat = half
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().cross(up).length() < 1e-9)
        })
        .unwrap()
        .id();
    (half, flat)
}

/// The half hollowed with a wall of `t` through its flat, in both modes: its volume within `near` of
/// the formula's, nothing found by the full check and nothing left open, and no edge with one face.
fn hollows(round: Round, seam: f64, t: f64, to: &Affine, near: f64) {
    let (half, flat) = halved(round, seam, to);
    let at = to.apply(Point3::ORIGIN);
    let tag = format!("{round:?} at {at:?}, seam at {seam}, wall {t}");
    hollows_half(round, (&half, flat), t, near, &tag);
}

/// [`hollows`] of a half already made, called `tag`.
fn hollows_half(round: Round, (half, flat): (&Brep, FaceId), t: f64, near: f64, tag: &str) {
    let want = round.left(t);
    for proofs in MODES {
        let tag = format!("{tag}, {proofs:?}");
        let made = with(proofs, |cx| {
            shell(half, &[flat], mm(-t), Join::Extend, cx)
                .unwrap_or_else(|e| panic!("{tag}: {e}"))
                .body
        });
        let got = volume(
            &made,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!((got - want).abs() < near, "{tag}: {got}, not {want}");
        let faces = if matches!(round, Round::Ball) { 3 } else { 5 };
        assert_eq!(made.faces().count(), faces, "{tag}");
        assert_eq!(made.regions().filter(|r| r.is_solid()).count(), 1, "{tag}");
        let sewn = made
            .edges()
            .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
            .all(|e| e.fins().len() == 2);
        assert!(sewn, "{tag}: an open edge");
        let report = with(Proofs::Prove, |cx| {
            scx_check::check(&made, cx, Scope::Full).unwrap()
        });
        assert!(
            report.list.is_empty() && report.undecided.is_empty() && report.class == Class::Solid,
            "{tag}: {report:?}"
        );
    }
}

/// The issue's turn: X, Y and Z go to these.
const TURNED: [[f64; 3]; 3] = [
    [0.8, 0.6 * 12.0 / 13.0, 0.6 * 5.0 / 13.0],
    [-0.6, 0.8 * 12.0 / 13.0, 0.8 * 5.0 / 13.0],
    [0.0, -5.0 / 13.0, 12.0 / 13.0],
];

/// `axes`, and the origin moved to `(d, -0.7 d, 0.3 d)`.
fn placed(axes: [[f64; 3]; 3], d: f64) -> Affine {
    let [x, y, z] = axes.map(|[x, y, z]| Vec3::new(x, y, z));
    Affine::from_axes(x, y, z, Point3::new(d, -0.7 * d, 0.3 * d))
}

/// A turn drawn at random, as a unit quaternion's.
fn any_turn(rng: &mut Rng) -> [[f64; 3]; 3] {
    let mut draw = || rng.next_signed_unit();
    let (q, l) = loop {
        let q = [draw(), draw(), draw(), draw()];
        let l = q.iter().map(|x| x * x).sum::<f64>();
        if (0.01..=1.0).contains(&l) {
            break (q, l.sqrt());
        }
    };
    let [x, y, z, w] = q.map(|v| v / l);
    [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y + z * w),
            2.0 * (x * z - y * w),
        ],
        [
            2.0 * (x * y - z * w),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z + x * w),
        ],
        [
            2.0 * (x * z + y * w),
            2.0 * (y * z - x * w),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ]
}

/// Every end of an edge on the half ball is read on the ball, poles too, and the ball's normal there
/// points out of it, from the face and from the table of its first uses alike.
#[test]
fn an_edge_that_ends_on_a_pole_is_read_on_the_ball() {
    let mut past = 0;
    for d in [0.0, 1e3, 1e4, 1e5, 1e6] {
        let to = placed(TURNED, d);
        let (half, flat) = halved(Round::Ball, 0.0, &to);
        let wall = half.faces().find(|f| f.id() != flat).unwrap();
        let Surface::Sphere(ball) = wall.surface() else {
            panic!("{:?}", wall.surface());
        };
        let mut known = FirstUses::default();
        known.read(wall, || Ok::<(), ()>(())).unwrap();
        let out = |uv: Point2| {
            assert!((0.0..=1.0).contains(&uv.y), "{d}: {uv:?}");
            let from = ball.point(uv) - ball.frame().origin();
            assert!(ball.normal(uv).as_vec().dot(from) > 4.9, "{d}: {uv:?}");
        };
        for u in wall.uses() {
            let e = u.edge();
            if let EdgeShape::Curve { interval, .. } = e.shape() {
                for t in [interval.min(), interval.max()] {
                    past += usize::from(!(0.0..=1.0).contains(&u.uv_at(t).y));
                    let uv = wall.uv_on_edge(e.id(), t).unwrap();
                    assert_eq!(known.uv_on_edge(wall, e.id(), t), Some(uv));
                    out(uv);
                }
            }
            let v = u.start().id();
            let uv = wall.uv_at_corner(v).unwrap();
            assert_eq!(known.uv_at_corner(wall, v), Some(uv));
            out(uv);
        }
    }
    // the images themselves do run past the poles, so the test asks something
    assert!(past > 0);
}

/// The four places of the issue, to the accuracy it asks for.
#[test]
fn a_half_ball_is_hollowed_at_every_place_of_the_issue() {
    for d in [1e3, 1e4, 1e5, 1e6] {
        hollows(Round::Ball, 0.0, 1.0, &placed(TURNED, d), 1.3e-5);
    }
}

/// `body` with every face and edge written as a spline. The faces keep their ids.
fn on_splines(body: &Brep) -> Brep {
    let doc = Document::default();
    let faces = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let mut draft = faces.edit();
    for e in faces.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let spline = curve.nurbs_over(*interval).unwrap();
        let interval = spline.domain();
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(spline)),
            interval,
        };
    }
    for f in faces.faces() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// The half ball written as splines is hollowed as the half ball itself is. At a pole its net has no
/// normal of its own, or one of its points' roundings, and a half circle was turned round for it and
/// vanished (`EdgeVanishes`).
#[test]
fn a_half_ball_of_splines_is_hollowed_as_the_ball_is() {
    let to = placed(TURNED, 1e3);
    for (seam, t) in [(0.0, 0.5), (90.0, 1.0), (37.0, 2.5)] {
        let (half, flat) = halved(Round::Ball, seam, &to);
        let half = on_splines(&half);
        let tag = format!("splines, seam at {seam}, wall {t}");
        let near = 1e-6 * Round::Ball.left(t);
        hollows_half(Round::Ball, (&half, flat), t, near, &tag);
    }
}

/// The reading of a net's pole is paid for: what the shell of the spline half ball takes is enough,
/// one unit less or any smaller share ends as exhausted, and a stop as cancelled.
#[test]
fn a_half_ball_of_splines_keeps_to_its_budget() {
    let (half, flat) = halved(Round::Ball, 0.0, &placed(TURNED, 1e3));
    let half = on_splines(&half);
    let doc = Document::default();
    let run = |cx: &mut PlainCx| {
        shell(&half, &[flat], mm(-1.0), Join::Extend, &mut cx.cx(&doc))
            .map(|_| ())
            .map_err(|e| e.kind())
    };
    let mut whole = PlainCx::new();
    assert_eq!(run(&mut whole), Ok(()));
    let used = whole.charged();
    assert_eq!(run(&mut PlainCx::with_budget(used)), Ok(()));
    for limit in (0..12).map(|i| used * i / 12).chain([used - 1]) {
        let got = run(&mut PlainCx::with_budget(limit));
        assert_eq!(got, Err(ErrorKind::Exhausted), "{limit} of {used}");
    }
    let (settings, stop) = (Settings::new(), Stop::new());
    stop.set();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = shell(&half, &[flat], mm(-1.0), Join::Extend, &mut cx);
    assert_eq!(
        got.map(|_| ()).map_err(|e| e.kind()),
        Err(ErrorKind::Cancelled)
    );
}

/// The seam in each of `seams`, the wall in four thicknesses, from the origin to `1.5e6` off it, turned
/// at random and one in four not turned.
fn anywhere(round: Round, seams: &[f64], seed: u64) {
    let mut rng = Rng::new(seed);
    for k in 0..144 {
        let far = [0.0, 1.0, 1e3, 1e4, 1e5, 1e6][k % 6] * (0.5 + rng.next_f64());
        let axes = if k % 4 == 0 {
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        } else {
            any_turn(&mut rng)
        };
        let seam = seams[(k / 6) % seams.len()];
        let t = [0.5, 1.0, 1.7, 2.5][(k / 36) % 4];
        hollows(round, seam, t, &placed(axes, far), 1e-6 * round.left(t));
    }
}

#[test]
fn a_half_ball_is_hollowed_anywhere() {
    let seams = [0.0, 90.0, 180.0, 270.0, 37.0, 200.0];
    anywhere(Round::Ball, &seams, 3982);
}

#[test]
fn a_half_cone_is_hollowed_anywhere() {
    anywhere(Round::Cone, &[0.0, 90.0, 180.0, 270.0], 3982);
}

/// Issue 4164. A piece of a generator past the hollow's tip left the
/// full check undecided between the wall and the opened flat.
#[test]
fn a_turned_half_cone_is_hollowed_between_quarter_turns() {
    for d in [0.0, 1.0] {
        let to = placed(TURNED, d);
        for seam in [25.0, 35.0, 37.0, 130.0, 215.0, 325.0] {
            for t in [1.0, 1.7] {
                hollows(Round::Cone, seam, t, &to, 1e-6 * Round::Cone.left(t));
            }
        }
    }
}
