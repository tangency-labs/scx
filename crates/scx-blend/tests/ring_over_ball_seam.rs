// Written for solidcorex. Apache-2.0.
//! Row `PF7158` (a case-lab report, `box_sphere_cap`): a cube of side 20 and a ball of radius
//! `R` below `10 sqrt 2` about its middle, in common: one ball face and six whole circles. The
//! ball's seam runs over one of the cube's faces, so that circle is two edges between the same
//! plane and the same ball. Rounded or chamfered it is one ring all the same, one face with
//! one seam of its own, as the other five are.
//!
//! The volumes are derived here: the six rings are solids of revolution about the cube faces'
//! axes and do not meet.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Half the cube's side.
const A: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_on(proofs, true, f)
}

/// [`with_cx`], or with a net that is the image of a plane or a ball taken as the net it is
/// (`promotes` false).
fn with_cx_on<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn body(r: f64) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        let at = Frame::new(Point3::new(-A, -A, -A), Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cube = block(&at, [mm(2.0 * A); 3], cx).unwrap().body;
        let ball = sphere(&Frame::WORLD, mm(r), cx).unwrap().body;
        boolean(&cube, &ball, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    })
}

#[derive(Debug, Clone, Copy)]
enum Ask {
    Round(f64),
    Bevel(f64),
}

/// The ball's part turned about z between heights `lo` and `hi`.
fn slice(r: f64, lo: f64, hi: f64) -> f64 {
    PI * (r * r * (hi - lo) - (hi * hi * hi - lo * lo * lo) / 3.0)
}

/// The cube and the ball in common, less six times what one ring takes.
fn truth(r: f64, ask: Ask) -> f64 {
    let kept = match ask {
        // the rolling ball's middle at height c, q from the axis, touches the ball at height t
        Ask::Round(s) => {
            let c = A - s;
            let q = ((r - s) * (r - s) - c * c).sqrt();
            let t = c * r / (r - s);
            let w = t - c;
            // the integral of sqrt(s^2 - w^2)
            let i = |w: f64| {
                0.5 * (w * (s * s - w * w).max(0.0).sqrt() + s * s * fmath::asin((w / s).min(1.0)))
            };
            let round = PI
                * ((q * q + s * s) * (s - w) + 2.0 * q * (i(s) - i(w))
                    - (s * s * s - w * w * w) / 3.0);
            slice(r, t, A) - round
        }
        // a cone's frustum between a foot s in along the plane and one s along the ball (D59)
        Ask::Bevel(s) => {
            let turn = fmath::acos(A / r) + s / r;
            let (r1, r2, t) = (
                (r * r - A * A).sqrt() - s,
                r * fmath::sin(turn),
                r * fmath::cos(turn),
            );
            slice(r, t, A) - PI * (A - t) * (r1 * r1 + r1 * r2 + r2 * r2) / 3.0
        }
    };
    slice(r, -r, r) - 6.0 * slice(r, A, r) - 6.0 * kept
}

fn ring_is_one_face(r: f64, ask: Ask, proofs: Proofs) {
    let out = ringed(&body(r), r, ask, proofs, true);
    let (got, want) = (volume_of(&out), truth(r, ask));
    let name = format!("R {r} {ask:?} {proofs:?}");
    assert!((got - want).abs() <= 1e-9 * want, "{name}: {got} {want}");
}

/// `sharp` with its circles blended, held to one face for each ring and a clean check.
fn ringed(sharp: &Brep, r: f64, ask: Ask, proofs: Proofs, promotes: bool) -> Brep {
    let name = format!("R {r} {ask:?} {proofs:?}");
    assert_eq!(sharp.faces().count(), 7, "{name}");
    // six circles, one of them in two where the ball's seam stands on it, and the seam's two
    // pieces
    assert_eq!(sharp.edges().count(), 9, "{name}");
    let edges = sharp
        .edges()
        .filter(|e| {
            let on: Vec<_> = e.fins().map(|f| f.face).collect();
            matches!(on[..], [a, b] if a != b)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let (size, section) = match ask {
        Ask::Round(s) => (Size::Radius(mm(s)), Section::Circle),
        Ask::Bevel(s) => (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord),
    };
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let out = with_cx_on(proofs, promotes, |cx| {
        blend_with(sharp, &asks, &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
    .done
    .body;
    // the ball, six planes, six rings; and by edges two rails and a seam for each ring, one
    // more where the ball's seam ends on a rail, and the ball's seam in two pieces
    assert_eq!(
        [out.faces().count(), out.edges().count()],
        [13, 21],
        "{name}"
    );
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
    assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
    out
}

fn volume_of(b: &Brep) -> f64 {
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

#[test]
fn a_rounded_circle_over_the_balls_seam_is_one_ring() {
    for r in [10.5, 11.0, 12.0] {
        for s in [0.3, 1.0] {
            ring_is_one_face(r, Ask::Round(s), Proofs::Sample);
        }
    }
    ring_is_one_face(10.5, Ask::Round(1.0), Proofs::Prove);
}

#[test]
fn a_chamfered_circle_over_the_balls_seam_is_one_ring() {
    for r in [10.5, 11.0, 12.0] {
        for s in [0.3, 1.0] {
            ring_is_one_face(r, Ask::Bevel(s), Proofs::Sample);
        }
    }
    ring_is_one_face(10.5, Ask::Bevel(1.0), Proofs::Prove);
}

/// Row `PF7235`: the same rounds on the body's NURBS images. The ring's net runs over the ball's
/// seam at both places the seam meets the circle, and keeps one seam of its own.
#[test]
fn a_rounded_circle_over_a_nurbs_balls_seam_is_one_ring() {
    for (r, s) in [(10.5, 1.0), (12.0, 0.3)] {
        let twin = scx_bodyq::nurbs_twin(&body(r), &[]).unwrap().body;
        let ask = Ask::Round(s);
        let out = ringed(&twin, r, ask, Proofs::Sample, false);
        // built on nets, not on the planes and the ball they stand for
        let plain = out
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)));
        assert_eq!(plain.count(), 0, "R {r}");
        let (got, want) = (volume_of(&out), truth(r, ask));
        // each ring's net is within the resolution, 1e-5, of the round over an area under
        // that of a tube's quarter as long as the ball's equator
        let area = 6.0 * (core::f64::consts::TAU * r) * (s * core::f64::consts::FRAC_PI_2);
        assert!((got - want).abs() <= 1e-5 * area, "R {r}: {got} {want}");
    }
}
