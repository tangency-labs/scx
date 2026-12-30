// Written for solidcorex. Apache-2.0.
//! A draft whose blends follow (the pin's #23040, issue #22803): a cylinder R 20 x 60 (and a
//! cone R 20 to 10 x 60) whose top rim is rounded 2, its side drafted 3 degrees about its
//! circle on z = 0. The round cannot be extended to meet the drafted side (leaning in, the cone
//! at z = 58 is at rho 16.95, inside the round's torus, rho 18 to 20), so it follows the side:
//! taken off, the side drafted, the new rim rounded 2 again. The body is the one drafted first
//! and rounded after.
//!
//! **Truth.** With `t` the tangent of the side's new lean (`rho = R - t z`), `q = sqrt(1 + t^2)`
//! and `r = 2`: the round's centre circle is at `z = H - r`, `rho_c = R - t (H - r) - r q`; it
//! meets the side at `z_s = H - r + r t / q`, where `rho_s = R - t z_s`; the frustum below
//! `z_s` is `pi z_s (R^2 + R rho_s + rho_s^2) / 3` and the cap above it `pi` times the integral
//! of `(rho_c + sqrt(r^2 - u^2))^2` for `u` from `r t / q` to `r`. Each result checks as
//! `Class::Solid`, has four faces (bottom, side, round, top) and encodes to the same bytes on a
//! second run.
//!
//! **Notches** (PF805): the same cylinder notched through its side, its round and its top
//! (4 wide, from 16 out, above z = 50), once on +y and once on +x and +y. The section at `z`
//! loses the part of its disc `rho` beyond 16 over a width of 4,
//! `2 sqrt(rho^2 - 4) + rho^2 asin(2 / rho) - 64`, integrated over the side's `rho` and the
//! round's. Each notch side's edge with the drafted round ends tangent to the top: the result's
//! check cut none of it away from the faces' traced intersection, and the draft did not end.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, atan, cos, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_offset::draft_faces;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

const DEG: f64 = PI / 180.0;
const R: f64 = 20.0;
const H: f64 = 60.0;
const ROUND: f64 = 2.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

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

/// The cylinder (`top == R`) or cone R 20 to `top` x 60 with its top rim rounded 2.
fn rounded(top: f64) -> Brep {
    let doc = Document::default();
    let body = if top == R {
        scx_make::cylinder(&Frame::WORLD, mm(R), mm(H), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    } else {
        scx_make::cone(
            &Frame::WORLD,
            [mm(R), mm(top)],
            mm(H),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let rim = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - H).abs() < 1e-9 && ((p.x * p.x + p.y * p.y).sqrt() - top).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![rim],
        size: AskSize::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body
}

/// The side: the cylinder or cone face.
fn side(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
        .unwrap()
        .id()
}

/// The closed-form volume for the side leaning to `rho = R - t z` (module docs).
fn truth(t: f64) -> f64 {
    let (r, q) = (ROUND, (1.0 + t * t).sqrt());
    let rho_c = R - t * (H - r) - r * q;
    let a = r * t / q;
    let z_s = H - r + a;
    let rho_s = R - t * z_s;
    let frustum = PI * z_s * (R * R + R * rho_s + rho_s * rho_s) / 3.0;
    let f = |u: f64| {
        rho_c * rho_c * u + rho_c * (u * (r * r - u * u).sqrt() + r * r * asin(u / r)) + r * r * u
            - u * u * u / 3.0
    };
    frustum + PI * (f(r) - f(a))
}

fn drafted(b: &Brep, angle: f64) -> Brep {
    drafted_to(b, angle, 4)
}

/// [`drafted`], to a body of `faces` faces.
fn drafted_to(b: &Brep, angle: f64, faces: usize) -> Brep {
    let floor = Plane::new(Frame::WORLD);
    let s = side(b);
    let run = || {
        with_cx(|cx| {
            draft_faces(
                b,
                &[s],
                &floor,
                UnitVec3::Z,
                scx_local::DraftAngle::FromFace(angle),
                cx,
            )
        })
        .unwrap()
        .body
    };
    let out = run();
    let again = run();
    assert_eq!(
        scx_record::encode(&out).unwrap(),
        scx_record::encode(&again).unwrap(),
        "a second run differs"
    );
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(out.faces().count(), faces);
    out
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{got} != {want}");
}

#[test]
fn the_truth_matches_the_pins_constants() {
    let t = tan(3.0 * DEG);
    close(truth(t), 64_086.644_031_166_45);
    close(truth(-t), 87_735.999_129_625_95);
    close(
        truth(tan(atan(1.0 / 6.0) + 3.0 * DEG)),
        36_435.608_305_851_325,
    );
}

#[test]
fn a_cylinders_side_drafts_in_under_its_rounded_rim() {
    let b = drafted(&rounded(R), 3.0 * DEG);
    close(vol(&b), truth(tan(3.0 * DEG)));
}

#[test]
fn a_cylinders_side_drafts_out_under_its_rounded_rim() {
    let b = drafted(&rounded(R), -3.0 * DEG);
    close(vol(&b), truth(-tan(3.0 * DEG)));
}

#[test]
fn a_cones_side_drafts_further_under_its_rounded_rim() {
    let b = drafted(&rounded(10.0), 3.0 * DEG);
    close(vol(&b), truth(tan(atan(1.0 / 6.0) + 3.0 * DEG)));
}

#[test]
fn a_plain_side_still_drafts_as_before() {
    // No blend on the side: the draft is the local operation alone.
    let doc = Document::default();
    let b = scx_make::cylinder(&Frame::WORLD, mm(R), mm(H), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let s = side(&b);
    let floor = Plane::new(Frame::WORLD);
    let ours = with_cx(|cx| {
        draft_faces(
            &b,
            &[s],
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(3.0 * DEG),
            cx,
        )
    })
    .unwrap()
    .body;
    let local = with_cx(|cx| {
        scx_local::draft_faces(
            &b,
            &[s],
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(3.0 * DEG),
            cx,
        )
    })
    .unwrap()
    .body;
    assert_eq!(
        scx_record::encode(&ours).unwrap(),
        scx_record::encode(&local).unwrap()
    );
    let t = tan(3.0 * DEG);
    let top = R - t * H;
    close(vol(&ours), PI * H * (R * R + R * top + top * top) / 3.0);
}

/// `b` less the notch along `out`.
fn notched(b: &Brep, out: Vec3) -> Brep {
    let doc = Document::default();
    let across = Vec3::Z.cross(out);
    let o = Point3::new(0.0, 0.0, 50.0) + out * 16.0 - across * 2.0;
    let tool = scx_make::block(
        &Frame::new(o, Vec3::Z, out).unwrap(),
        [mm(8.0), mm(4.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(b, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// What one notch takes from the body of [`truth`]`(t)`: the module's section, by Simpson's
/// rule over `z` on the side and over the angle about the round's centre on the round.
fn notch_truth(t: f64) -> f64 {
    let section = |rho: f64| 2.0 * (rho * rho - 4.0).sqrt() + rho * rho * asin(2.0 / rho) - 64.0;
    let simpson = |a: f64, b: f64, f: &dyn Fn(f64) -> f64| {
        let n = 2000;
        let h = (b - a) / f64::from(n);
        (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * f(a + h * f64::from(i))
            })
            .sum::<f64>()
            * h
            / 3.0
    };
    let (r, q) = (ROUND, (1.0 + t * t).sqrt());
    let rho_c = R - t * (H - r) - r * q;
    let z_s = H - r + r * t / q;
    simpson(50.0, z_s, &|z| section(R - t * z))
        + simpson(atan(t), PI / 2.0, &|a| {
            section(rho_c + r * cos(a)) * r * cos(a)
        })
}

#[test]
fn a_notched_cylinders_side_drafts_in_under_its_rounded_rim() {
    let t = tan(0.5 * DEG);
    let one = notched(&rounded(R), Vec3::Y);
    close(
        // the round's piece over the side's seam is one face (row PF7072)
        vol(&drafted_to(&one, 0.5 * DEG, 8)),
        truth(t) - notch_truth(t),
    );
}

#[test]
fn a_twice_notched_cylinders_side_drafts_in_under_its_rounded_rim() {
    let t = tan(0.5 * DEG);
    let two = notched(&notched(&rounded(R), Vec3::X), Vec3::Y);
    close(
        vol(&drafted_to(&two, 0.5 * DEG, 13)),
        truth(t) - 2.0 * notch_truth(t),
    );
}

/// A radial hole (r 0.5, at z 59) through the round alone, the side drafted 0.5 degrees. The pin
/// loses the hole (`bug:drafted-cylinder-loses-radial-hole`); the part is the drafted one drilled after.
#[test]
fn a_radial_hole_in_the_round_is_never_lost() {
    let axis = Frame::new(Point3::new(10.0, 0.0, 59.0), Vec3::X, Vec3::Y).unwrap();
    let drill = with_cx(|cx| scx_make::cylinder(&axis, mm(0.5), mm(20.0), cx))
        .unwrap()
        .body;
    let drilled = |b: &Brep| {
        with_cx(|cx| boolean(b, &drill, BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let body = drilled(&rounded(R));
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 1.0))
        .unwrap()
        .id();
    let floor = Plane::new(Frame::WORLD);
    let got = with_cx(|cx| {
        draft_faces(
            &body,
            &[wall],
            &floor,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(0.5 * DEG),
            cx,
        )
    });
    if let Ok(got) = got {
        close(
            vol(&got.body),
            vol(&drilled(&drafted(&rounded(R), 0.5 * DEG))),
        );
    }
}

/// The pin's #34006 `a_side_drafted_out_under_a_boss_over_its_round_joins_the_boss`
/// (solidcraft#33728): the cylinder R 20 x 60 rounded 2 at its top rim, and a boss r 2.4, 4.8
/// high, standing on z = 60 about (21, 0): over the round, which falls away below z = 60 past
/// rho 18, so the union keeps it a lump of its own. The side drafted 3 degrees out carries the
/// rim out to rho 20 + 60 tan 3 and the top flat out past rho 21: the boss then stands on it,
/// one solid with the body. The boss lies above z = 60 and the body below, so the volumes add:
/// [`truth`] and pi 2.4^2 4.8. Drafted 3 degrees in, the rim moves away from the boss, which
/// stays a lump apart: two lumps.
#[test]
fn a_side_drafted_out_under_a_boss_over_its_round_joins_the_boss() {
    let doc = Document::default();
    let boss = PI * 2.4 * 2.4 * 4.8;
    let t = tan(3.0 * DEG);
    for (angle, rim, lumps) in [(-3.0 * DEG, truth(-t), 1), (3.0 * DEG, truth(t), 2)] {
        let pad = scx_make::cylinder(
            &Frame::new(Point3::new(21.0, 0.0, 60.0), Vec3::Z, Vec3::X).unwrap(),
            mm(2.4),
            mm(4.8),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let b = with_cx(|cx| boolean(&rounded(R), &pad, BooleanOp::Union, cx))
            .unwrap()
            .body;
        assert_eq!(b.lumps().count(), 2, "{angle}: two lumps before");
        let s = b
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - R).abs() < 1e-9)
            })
            .unwrap()
            .id();
        let floor = Plane::new(Frame::WORLD);
        let out = with_cx(|cx| {
            draft_faces(
                &b,
                &[s],
                &floor,
                UnitVec3::Z,
                scx_local::DraftAngle::FromPull(angle),
                cx,
            )
        })
        .unwrap_or_else(|e| panic!("{angle}: {e:?}"))
        .body;
        close(vol(&out), rim + boss);
        assert_eq!(out.lumps().count(), lumps, "{angle}");
        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
        assert!(found.is_clean(), "{angle}: {found:?}");
    }
}
