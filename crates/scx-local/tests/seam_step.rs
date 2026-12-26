// Written for solidcorex. Apache-2.0.
//! The seam step of the face replacement (research 80 `SE1d`, the seam proposal researched
//! by N3MI): a hole whose moved rim meets its neighbour's seam, on a drum and through a
//! torus's tube, held to closed-form volumes, to the check and to equal bytes on a second
//! run; and the kept face turned back to its input seam where its rim allows.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use common::{class, doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Done, Scratch};
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{LocalError, Motion, Moved, move_faces};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::Surface;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs(), "{a} != {b}");
}

fn mv(b: &Brep, faces: &[FaceId], by: Motion) -> Result<Done<Moved>, LocalError> {
    with_cx(|cx| move_faces(b, faces, by, cx))
}

/// Moves, then holds the result to the check, its volume and a second run's bytes.
fn moved(b: &Brep, faces: &[FaceId], by: Motion, want: f64) -> Brep {
    let done = mv(b, faces, by).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = mv(b, faces, by).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn turn(deg: f64) -> Motion {
    Motion::Rotate {
        point: Point3::ORIGIN,
        axis: UnitVec3::Z,
        angle: deg.to_radians(),
    }
}

/// The face on the cylinder of radius `r`.
fn on_cylinder(b: &Brep, r: f64) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9))
        .unwrap()
        .id()
}

/// The complete elliptic integrals `K(k)` and `E(k)` by the arithmetic-geometric mean
/// (Abramowitz and Stegun 17.6).
fn elliptic(k: f64) -> (f64, f64) {
    let (mut a, mut b, mut c) = (1.0_f64, (1.0 - k * k).sqrt(), k);
    let (mut sum, mut p) = (0.5 * c * c, 0.5);
    while c.abs() > 1e-17 {
        (a, b, c) = ((a + b) / 2.0, (a * b).sqrt(), (a - b) / 2.0);
        p *= 2.0;
        sum += p * c * c;
    }
    let big_k = PI / (2.0 * a);
    (big_k, big_k * (1.0 - sum))
}

/// The volume a drill of radius `r` takes from a drum of radius `big_r`, its axis square to
/// the drum's through it, starting `d` from that axis:
/// `4R/3 ((R^2 + r^2) E(k) - (R^2 - r^2) K(k)) - π r^2 d` with `k = r / R`.
fn hole(big_r: f64, r: f64, d: f64) -> f64 {
    let (k, e) = elliptic(r / big_r);
    let lens = 4.0 * big_r / 3.0 * ((big_r * big_r + r * r) * e - (big_r * big_r - r * r) * k);
    lens - PI * r * r * d
}

/// The drum of radius 50 and height 120 about z, its seam at +x, drilled with a hole of
/// radius 3 from 30 out through the wall at height 60, the rim 1.7 degrees short of the seam
/// (the `SE1b` drum).
fn drum() -> Brep {
    let d = doc();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let drum = scx_make::cylinder(&plain, mm(50.0), mm(120.0), &mut PlainCx::new().cx(&d)).unwrap();
    let at = fmath::asin(3.0 / 50.0) + 1.7_f64.to_radians();
    let (c, s) = (fmath::cos(at), fmath::sin(at));
    let start = Point3::new(30.0 * c, 30.0 * s, 60.0);
    let frame = Frame::new(start, Vec3::new(c, s, 0.0), Vec3::Z).unwrap();
    let drill = scx_make::cylinder(&frame, mm(3.0), mm(25.0), &mut PlainCx::new().cx(&d)).unwrap();
    with_cx(|cx| boolean(&drum.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The drum's hole: its wall and its floor (the plane square to the hole's axis).
fn drum_hole(b: &Brep) -> [FaceId; 2] {
    let floor = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5))
        .unwrap()
        .id();
    [on_cylinder(b, 3.0), floor]
}

const DRUM: f64 = PI * 50.0 * 50.0 * 120.0;

/// The hole's wall offset 2 into the drum: radius 5, its rim from 0.6 degrees before the
/// drum's seam to 10.9 past it. Refused `ClosedTraced` before the step; now the drum less
/// the radius-5 hole. The drum's seam is turned for the replacement and put back after,
/// across the rim that crosses it (`scx_brep::seam::turn_back`, as the pin's `turn_seam`
/// back): the drum's surface as it was, its seam cut in two by the hole.
#[test]
fn a_hole_offset_across_a_drum_s_seam() {
    let b = drum();
    let wall = on_cylinder(&b, 50.0);
    let out = moved(
        &b,
        &[on_cylinder(&b, 3.0)],
        Motion::Offset(mm(-2.0)),
        DRUM - hole(50.0, 5.0, 30.0),
    );
    let face = out.face(wall).unwrap();
    assert_eq!(face.surface(), b.face(wall).unwrap().surface());
    let uses: Vec<_> = face.record().loops.iter().flat_map(|l| &l.uses).collect();
    let seam_uses = uses
        .iter()
        .filter(|u| uses.iter().filter(|w| w.edge == u.edge).count() == 2)
        .count();
    assert_eq!(seam_uses, 4);
}

/// Offset 1 out of the drum the rim shrinks away from the seam: the drum's seam is turned
/// for the replacement and turned back after, the drum's surface as it was.
#[test]
fn a_kept_drum_turns_back_to_its_seam() {
    let b = drum();
    let wall = on_cylinder(&b, 50.0);
    let out = moved(
        &b,
        &[on_cylinder(&b, 3.0)],
        Motion::Offset(mm(1.0)),
        DRUM - hole(50.0, 2.0, 30.0),
    );
    assert_eq!(
        out.face(wall).unwrap().surface(),
        b.face(wall).unwrap().surface()
    );
}

/// The hole turned 6 degrees about the drum's axis, across the seam, and 3 away from it: a
/// rigid turn of a radial hole keeps the volume. The first was refused `ClosedTraced`
/// before the step.
#[test]
fn a_hole_turned_across_a_drum_s_seam() {
    let b = drum();
    let want = DRUM - hole(50.0, 3.0, 30.0);
    close(vol(&b), want);
    let faces = drum_hole(&b);
    moved(&b, &faces, turn(-6.0), want);
    moved(&b, &faces, turn(3.0), want);
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` by Newton's method on `P_n`.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 - 0.25) / (n as f64 + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The volume a drill of radius `a` along the axis, centred on the tube's centre circle,
/// takes from the torus `R`, `r` (`a < r`): the tube's height `2 sqrt(r^2 - (ρ - R)^2)` over
/// the drill's disc, by Gauss-Legendre across the radius and the trapezoid rule round it
/// (spectral for the periodic, analytic integrand), at `n` and `m` nodes.
fn drilled(big: f64, r: f64, a: f64, n: usize, m: usize) -> f64 {
    let mut total = 0.0;
    for (x, w) in gauss(n) {
        let s = (x + 1.0) * a / 2.0;
        let round: f64 = (0..m)
            .map(|j| {
                let t = 2.0 * PI * j as f64 / m as f64;
                let rho = fmath::hypot(big + s * fmath::cos(t), s * fmath::sin(t));
                2.0 * (r * r - (rho - big) * (rho - big)).sqrt()
            })
            .sum();
        total += w * a / 2.0 * s * round * 2.0 * PI / m as f64;
    }
    total
}

/// The tube less a drill of radius `a`, converged: two orders agree to 1e-13.
fn torus_less(a: f64) -> f64 {
    let (lo, hi) = (
        drilled(40.0, 10.0, a, 30, 192),
        drilled(40.0, 10.0, a, 50, 384),
    );
    assert!((lo - hi).abs() < 1e-13 * hi, "{lo} {hi}");
    2.0 * PI * PI * 40.0 * 100.0 - hi
}

/// The torus of radii 40 and 10 about z, its tube seam (the meridian) at +x, drilled along z
/// through the tube with a hole of radius 3 centred on the tube's centre circle, the rim 1.7
/// degrees short of the seam (#22804's shape).
fn torus() -> Brep {
    let d = doc();
    let plain = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let t = scx_make::torus(&plain, mm(40.0), mm(10.0), &mut PlainCx::new().cx(&d)).unwrap();
    let at = fmath::asin(3.0 / 40.0) + 1.7_f64.to_radians();
    let (c, s) = (fmath::cos(at), fmath::sin(at));
    let frame = Frame::new(Point3::new(40.0 * c, 40.0 * s, -20.0), Vec3::Z, Vec3::X).unwrap();
    let drill = scx_make::cylinder(&frame, mm(3.0), mm(40.0), &mut PlainCx::new().cx(&d)).unwrap();
    with_cx(|cx| boolean(&t.body, &drill.body, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The drill's wall offset 2 into the torus, its rims then across the tube seam, and turned
/// 4 degrees across it and away: each refused `ClosedTraced` before the step (the offset and
/// the turn across), now the torus less the drill of radius 5 or 3.
#[test]
fn a_drill_moved_across_a_torus_s_tube_seam() {
    let b = torus();
    let three = torus_less(3.0);
    close(vol(&b), three);
    let wall = on_cylinder(&b, 3.0);
    moved(&b, &[wall], Motion::Offset(mm(-2.0)), torus_less(5.0));
    moved(&b, &[wall], turn(-4.0), three);
    let away = moved(&b, &[wall], turn(4.0), three);
    // Away from the seam the torus turns back to its input surface.
    let tube = away
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    assert_eq!(tube.surface(), b.face(tube.id()).unwrap().surface());
}

/// A ball of 10 less the cap past a flat 8 off its centre, stretched askew: the ball's face is a
/// closed spline, and the flat's rim, an ellipse on its own axes, keeps its uv at a moved parameter.
fn stretched_ball() -> Brep {
    let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let ball = scx_testkit::bodies::made::sphere(&up, mm(10.0), &doc())
        .unwrap()
        .body;
    let n = Vec3::new(0.5, 0.8, 0.35);
    let n = n * (1.0 / n.length());
    let a = n.cross(Vec3::Z);
    let a = a * (1.0 / a.length());
    let at = Point3::ORIGIN + n * 8.0 - a * 20.0 - n.cross(a) * 20.0;
    let block =
        scx_testkit::bodies::made::block(&Frame::new(at, n, a).unwrap(), [mm(40.0); 3], &doc())
            .unwrap()
            .body;
    let cut = with_cx(|cx| boolean(&ball, &block, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mut d = cut.edit();
    let skew = scx_num::math::Affine::from_axes(
        Vec3::new(2.0, 0.5, 0.0),
        Vec3::new(0.3, 1.0, 0.2),
        Vec3::new(0.0, 0.1, 1.0),
        Point3::ORIGIN,
    );
    d.transform(&skew, &doc()).unwrap();
    d.finish(&doc()).unwrap().0
}

/// The seam of a stretched ball turned past its flat: the flat's rim is moved a whole turn in uv and
/// keeps the parameter it is at, so the body finishes with every pcurve on its edge. The rim lost its
/// parameter there, and ended 3.6 mm from its vertex.
#[test]
fn a_stretched_balls_seam_turns_past_its_flat() {
    use scx_brep::seam::{Gap, SeamRoom, turn_seam};
    use scx_brep::{EdgeShape, UseGeom};
    use scx_curve::{Curve2, ParamShift};

    let ball = stretched_ball();
    let net = ball
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    // the ball less its cap of height 2, by the stretch's determinant
    let want = 1.81 * PI * (4000.0 - 4.0 * 28.0) / 3.0;
    for by in [0.4, 0.6, 0.9] {
        let mut d = ball.edit();
        let gap = Gap::WHOLE;
        turn_seam(&mut d, net, &SeamRoom::Turn { by, gap }, &doc()).unwrap();
        let (turned, _) = d
            .finish(&doc())
            .unwrap_or_else(|e| panic!("{by}: {}", e.cause));
        let mut moved = 0;
        for u in turned.face(net).unwrap().uses() {
            let (
                EdgeShape::Curve { curve, .. },
                UseGeom::Pcurve {
                    curve: pc,
                    interval,
                },
            ) = (u.edge().shape(), u.geom())
            else {
                continue;
            };
            if matches!(pc, Curve2::OnChart(o) if o.shift() != ParamShift::NONE) {
                moved += 1;
            }
            for k in 0..=200 {
                let t = interval.min() + interval.length() * f64::from(k) / 200.0;
                let on = turned.face(net).unwrap().surface().point(pc.point(t));
                let miss = (on - curve.point(t)).length();
                assert!(miss <= 1e-9, "{by} at {t}: {miss:e}");
            }
        }
        assert_eq!(moved, 1, "{by}: the rim is at its own moved parameter");
        close(vol(&turned), want);
        assert_eq!(class(&turned), Class::Solid, "{by}");
    }
}
