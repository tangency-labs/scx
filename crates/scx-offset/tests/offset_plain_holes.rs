// Written for solidcorex. Apache-2.0.
//! A plain hole opening on a moved plane, filled before the move and drilled again after it
//! (the pin's #24675, `offset_faces/holes.rs`): a frustum's rounded top moved up past where
//! the narrowing wall reaches inside the hole.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

/// A frame at `o` along z, its x axis turned `turn` about z (where its circles start).
fn up(o: [f64; 3], turn: f64) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap()
}

fn edges(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4.0;
                on(curve.point(t))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The plane face square to z through `(0, 0, z)`.
fn flat_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = s.frame().z().as_vec();
                n.z.abs() > 1.0 - 1e-12 && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

/// Five-point Gauss-Legendre on 400 pieces after `z = a + (b - a) u^2 (3 - 2u)` (the pin
/// test's rule, which takes the square-root ends out of the integrand).
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let inner = (5.0 - 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let outer = (5.0 + 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let w_inner = (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0;
    let w_outer = (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0;
    let nodes = [
        (0.0, 128.0 / 225.0),
        (inner, w_inner),
        (-inner, w_inner),
        (outer, w_outer),
        (-outer, w_outer),
    ];
    let pieces = 400;
    let h = 1.0 / f64::from(pieces);
    let mut sum = 0.0;
    for i in 0..pieces {
        let mid = (f64::from(i) + 0.5) * h;
        for (x, w) in nodes {
            let u = mid + 0.5 * h * x;
            let at = a + (b - a) * u * u * (3.0 - 2.0 * u);
            sum += 0.5 * h * w * f(at) * (b - a) * 6.0 * u * (1.0 - u);
        }
    }
    sum
}

/// The frustum r 2 to 1, 3 high, its top rim rounded 0.1, less the hole r 0.12 at x = `c`
/// from z 2 up past the top (its circle starting at 0.6131 rad, as the pin's test drills it).
fn frustum_with_hole(c: f64) -> Brep {
    let part = scx_make::cone(
        &up([0.0; 3], 0.0),
        [mm(2.0), mm(1.0)],
        mm(3.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let rim = edges(&part, |p| {
        (p.z - 3.0).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - 1.0).abs() < 1e-7
    });
    assert!(!rim.is_empty(), "the top rim");
    let ask = BlendAsk {
        edges: rim,
        section: Section::Circle,
        size: Size::Radius(mm(0.1)),
    };
    let rounded = with_cx(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let drill = scx_make::cylinder(
        &up([c, 0.0, 2.0], 0.6131),
        mm(0.12),
        mm(1.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&rounded, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Whether an edge of `b` records the pin's retry.
fn retried(b: &Brep) -> bool {
    b.edges()
        .any(|e| e.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::PinRetry))
}

/// The closed form of the pin's test: the rounded frustum 3.8 high less the hole's column
/// from z 2 up, slice by slice, `A(z) = pi R(z)^2 - lens(R(z))`.
fn moved_volume(c: f64) -> f64 {
    let (top, r, h) = (3.8_f64, 0.1_f64, 0.12_f64);
    let k = (10.0_f64 / 9.0).sqrt();
    let zc = top - r;
    let rc = 2.0 - zc / 3.0 - r * k;
    let zt = zc + r / (3.0 * k);
    let radius = |z: f64| {
        if z <= zt {
            2.0 - z / 3.0
        } else {
            rc + ((r * r - (z - zc) * (z - zc)).max(0.0)).sqrt()
        }
    };
    let at_radius = |want: f64| {
        if want >= radius(zt) {
            3.0 * (2.0 - want)
        } else {
            zc + ((r * r - (want - rc) * (want - rc)).max(0.0)).sqrt()
        }
    };
    let rounded = PI / 3.0 * zt * (4.0 + 2.0 * radius(zt) + radius(zt) * radius(zt))
        + integral(zt, top, |z| PI * radius(z) * radius(z));
    let lens = |big: f64| {
        if big >= c + h {
            return PI * h * h;
        }
        if big <= c - h {
            return 0.0;
        }
        let al = fmath::acos(((c * c + big * big - h * h) / (2.0 * c * big)).clamp(-1.0, 1.0));
        let be = fmath::acos(((c * c + h * h - big * big) / (2.0 * c * h)).clamp(-1.0, 1.0));
        big * big * (al - fmath::sin(al) * fmath::cos(al))
            + h * h * (be - fmath::sin(be) * fmath::cos(be))
    };
    let mut cuts = vec![2.0, zt, top];
    for want in [c + h, c - h] {
        let z = at_radius(want);
        if z > 2.0 && z < top {
            cuts.push(z);
        }
    }
    cuts.sort_by(f64::total_cmp);
    let hole: f64 = cuts
        .windows(2)
        .map(|w| integral(w[0], w[1], |z| lens(radius(z))))
        .sum();
    rounded - hole
}

/// #24675 (stress-corpus S0389): the frustum with its hole at x = 0.85 and 0.8799, reaching
/// into the round, its top moved up 0.8. The cone's wall narrows to r 0.7333 at z 3.8, inside
/// the hole: the hole's rim and the top's outer rim cross, and the round put back runs out
/// at the hole (main refused both). The part as modelled is the one moved first and drilled
/// after. Each against the pin test's closed form, itself checked by the pin's hand values
/// (and the third, x = 0.50, below).
#[test]
fn a_hole_the_narrowing_cone_passes_through_is_drilled_up_to_the_moved_top() {
    for (c, hand) in [
        (0.85_f64, 23.824_138_550_213_3),
        (0.8799, 23.828_159_087_458),
        (0.50, 23.807_989_678_072),
    ] {
        let want = moved_volume(c);
        assert!(
            (want - hand).abs() <= 1e-12 * hand,
            "c {c}: the closed form {want}, by hand {hand}"
        );
    }
    for c in [0.85_f64, 0.8799] {
        let want = moved_volume(c);
        let body = frustum_with_hole(c);
        let top = flat_at(&body, 3.0);
        let got = with_cx(|cx| offset_faces(&body, &[(top, mm(0.8))], Join::Extend, cx))
            .unwrap_or_else(|e| panic!("c {c}: the top moves up: {e:?}"));
        assert_eq!(class(&got.body), Class::Solid, "c {c}");
        assert!(retried(&got.body), "c {c}: the pin's retry (RD70) recorded");
        let v = vol(&got.body);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "c {c}: volume {v:.13}, want {want:.13}"
        );
    }
}

/// A plain hole well inside a moved plane whose move builds anyway (a block's top raised,
/// a blind hole in it) takes the ordinary route: no retry is recorded, and the hole runs on
/// up to the moved top.
#[test]
fn a_hole_in_a_top_that_moves_takes_no_retry() {
    let block = scx_make::block(
        &up([0.0; 3], 0.0),
        [mm(10.0), mm(10.0), mm(5.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let drill = scx_make::cylinder(
        &up([5.0, 5.0, 2.0], 0.0),
        mm(1.0),
        mm(4.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| boolean(&block, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let top = flat_at(&body, 5.0);
    let got = with_cx(|cx| offset_faces(&body, &[(top, mm(1.0))], Join::Extend, cx)).unwrap();
    assert!(!retried(&got.body), "no retry");
    let want = 600.0 - PI * 4.0;
    let v = vol(&got.body);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v}, want {want}");
}

/// PF1841: the same frustum with its hole at x = 0.50, clear of the round: the pin builds the
/// plain move (the rounded frustum 3.8 high less the hole, 23.807989678072). Taking the rim
/// round off, the delete's gate must clear the hole's wall: the round's pieces are quarter-turn
/// control boxes, each holding the whole quarter disc and so the hole, but the ring is coaxial,
/// so what its heal adds keeps to a band about the axis the bore lies inside (`scx_local`
/// delete `ring_band`).
#[test]
fn a_hole_clear_of_the_round_follows_the_moved_top() {
    let c = 0.50;
    let want = moved_volume(c);
    let body = frustum_with_hole(c);
    let top = flat_at(&body, 3.0);
    let got = with_cx(|cx| offset_faces(&body, &[(top, mm(0.8))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("the top moves up: {e:?}"));
    assert_eq!(class(&got.body), Class::Solid);
    let v = vol(&got.body);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "volume {v:.13}, want {want:.13}"
    );
}

/// The frustum of [`frustum_with_hole`] with its hole drilled by a cylinder whose side is the
/// exact NURBS image of its own (periodic, as scx makes and reads every closed NURBS face), as
/// an app that hands its walls over as NURBS drills it: the hole's wall a NURBS face.
fn frustum_with_nurbs_hole(c: f64) -> Brep {
    let part = scx_make::cone(
        &up([0.0; 3], 0.0),
        [mm(2.0), mm(1.0)],
        mm(3.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let rim = edges(&part, |p| {
        (p.z - 3.0).abs() < 1e-7 && (fmath::hypot(p.x, p.y) - 1.0).abs() < 1e-7
    });
    let ask = BlendAsk {
        edges: rim,
        section: Section::Circle,
        size: Size::Radius(mm(0.1)),
    };
    let rounded = with_cx(|cx| blend(&part, &[ask], cx)).unwrap().done.body;
    let drill = scx_make::cylinder(
        &up([c, 0.0, 2.0], 0.6131),
        mm(0.12),
        mm(1.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let side: Vec<FaceId> = drill
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let drill = as_nurbs(&drill, &side);
    let body = with_cx(|cx| boolean(&rounded, &drill, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // The Boolean writes a NURBS wall that is its cylinder as that cylinder (row PF4669, the
    // pin's merge copy `copy_and_add_analytics`), so the hole's wall, the one cylinder of
    // radius 0.12, is turned into its NURBS image again after it: the face these tests read.
    let wall: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(s) if (s.radius().mm() - 0.12).abs() < 1e-9))
        .map(scx_brep::Face::id)
        .collect();
    let body = as_nurbs(&body, &wall);
    assert_eq!(class(&body), Class::Solid, "c {c}: the drilled frustum");
    assert_eq!(
        body.faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .count(),
        1,
        "c {c}: the hole's wall is NURBS"
    );
    body
}

/// `body` with the faces `faces` turned into the exact NURBS images of their surfaces
/// (periodic where closed, as scx makes and reads every closed NURBS face), pcurves fitted.
fn as_nurbs(body: &Brep, faces: &[FaceId]) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = body.edit();
    for &f in faces {
        let face = body.face(f).unwrap();
        let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(n).with_smooth_periods());
    }
    for &f in faces {
        d.write_pcurves_fitting(f, &doc, scx_brep::op::Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// PF1841 with a NURBS bore: the frustum's hole at x = 0.50, clear of the round, its wall a
/// NURBS cylinder. Taking the rim round off, the delete's band clears the bore by its control
/// points (they lie within 0.5 + 2 * 0.12 of the axis, inside the round's annulus from 0.9),
/// so the top moves up as with the analytic bore, to the pin test's closed form. Main refused
/// it `MeetsOtherFaces` on the bore (the band read only analytic cylinders).
#[test]
fn a_nurbs_hole_clear_of_the_round_follows_the_moved_top() {
    let c = 0.50;
    let want = moved_volume(c);
    let body = frustum_with_nurbs_hole(c);
    let top = flat_at(&body, 3.0);
    let got = with_cx(|cx| offset_faces(&body, &[(top, mm(0.8))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("the top moves up: {e:?}"));
    assert_eq!(class(&got.body), Class::Solid);
    assert!(!retried(&got.body), "no retry");
    let v = vol(&got.body);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "volume {v:.13}, want {want:.13}"
    );
}

/// PF2072: the #24675 hole at x = 0.85 through the round, its wall a NURBS cylinder. The rim
/// round's deletion reads the wall as the cylinder `scx_surface::recognize` proves it to be
/// (scx-local's mouths, #23106, read only analytic walls and refused `MixedLoops`), so it
/// builds as the analytic bore does, by the pin's retry, to the pin test's closed form.
#[test]
fn a_nurbs_hole_through_the_round_is_drilled_up_to_the_moved_top() {
    let c = 0.85;
    let want = moved_volume(c);
    let body = frustum_with_nurbs_hole(c);
    let top = flat_at(&body, 3.0);
    let got = with_cx(|cx| offset_faces(&body, &[(top, mm(0.8))], Join::Extend, cx))
        .unwrap_or_else(|e| panic!("the top moves up: {e:?}"));
    assert_eq!(class(&got.body), Class::Solid);
    let v = vol(&got.body);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "volume {v:.13}, want {want:.13}, retried {}",
        retried(&got.body)
    );
}

/// The work that move says is the least limit that makes it: the looks for the hole and the net of its wall
/// are in it, and a wall left unread for want of budget is not a move without a hole.
#[test]
fn a_nurbs_hole_through_the_round_is_drilled_on_the_work_it_says() {
    let body = frustum_with_nurbs_hole(0.85);
    let asks = [(flat_at(&body, 3.0), mm(0.8))];
    let doc = Document::default();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&body, &asks, Join::Extend, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}
