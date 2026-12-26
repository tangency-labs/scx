// Written for solidcorex. Apache-2.0.
//! A cube's corner on a ball a little more than the pole zone from the ball's pole, the corner's
//! two walls passing the pole within it (PF8331).
//!
//! The ball has radius 1 about (0, 0, 1), its poles on z. The cube has side 2 and a corner at the
//! origin, and is turned by `a` about an axis `k` through it, so its corner by the ball's pole
//! (0, 0, 2) stands `2 a |(kx, ky)|` from the pole and the walls there `2 a |kx|` and `2 a |ky|`.
//! Each wall's circle is cut where it passes the pole; that cut stands on the cube's top edge too,
//! `1e-10` over it. Cut on the wall alone, both circles were left out of both bodies, and the ball
//! was taken as wholly out of the cube (an empty intersection that checked clean) or wholly in it.
//!
//! The volumes are held to `pi/3 + a (kx - ky) pi/2` for what the two share: each wall moves by
//! `a kx` or `-a ky` over half a disc of area `pi/2`. What is left out is under `2 a^2`.
#![allow(
    clippy::disallowed_methods, // the closed form and the turn; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// `v` turned by `a` about the unit axis `k` (Rodrigues' formula).
fn turned(k: Vec3, a: f64, v: Vec3) -> Vec3 {
    let (s, c) = a.sin_cos();
    v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
}

fn cube(k: Vec3, a: f64) -> Brep {
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        turned(k, a, Vec3::Z),
        turned(k, a, Vec3::X),
    )
    .unwrap();
    made::block(&at, [Length::from_mm(2.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The ball, its seam at `seam` radians from +x.
fn ball(seam: f64) -> Brep {
    let x = Vec3::new(seam.cos(), seam.sin(), 0.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, x).unwrap();
    made::sphere(&at, Length::from_mm(1.0), &Document::default())
        .unwrap()
        .body
}

/// One operation that does not hold.
struct Wrong {
    /// It is the cube less the ball.
    cube_less_ball: bool,
    /// The refusal, where it gave no body.
    refusal: Option<BooleanError>,
    said: String,
}

fn told(wrong: &[Wrong]) -> String {
    let said: Vec<&str> = wrong.iter().map(|w| w.said.as_str()).collect();
    said.join("\n")
}

/// Union, intersection and both cuts, both orders, both modes: what does not hold.
fn wrong(k: Vec3, a: f64, seam: f64) -> Vec<Wrong> {
    let (cube, ball) = (cube(k, a), ball(seam));
    let whole = 4.0 * PI / 3.0;
    let shared = PI / 3.0 + a * (k.x - k.y) * FRAC_PI_2;
    let mut out = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (cube_first, op, want) in [
            (true, BooleanOp::Union, 8.0 + whole - shared),
            (false, BooleanOp::Union, 8.0 + whole - shared),
            (true, BooleanOp::Intersect, shared),
            (false, BooleanOp::Intersect, shared),
            (true, BooleanOp::Subtract, 8.0 - shared),
            (false, BooleanOp::Subtract, whole - shared),
        ] {
            let (l, r) = if cube_first {
                (&cube, &ball)
            } else {
                (&ball, &cube)
            };
            let cube_less_ball = cube_first && matches!(op, BooleanOp::Subtract);
            let doc = Document::default();
            let mut settings = Settings::new();
            settings.proofs = proofs;
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let name = format!("turn {a:e}, seam {seam}, {proofs:?}, {op:?} of {want}");
            let body = match boolean(l, r, op, &mut cx) {
                Ok(done) => done.body,
                Err(e) => {
                    out.push(Wrong {
                        cube_less_ball,
                        said: format!("{name}: {e:?}"),
                        refusal: Some(e),
                    });
                    continue;
                }
            };
            let got = scx_mass::volume(
                &body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let mut fault = |said: String| {
                out.push(Wrong {
                    cube_less_ball,
                    refusal: None,
                    said,
                });
            };
            if !got.is_finite() || (got - want).abs() > 2.0 * a * a + 2e-8 {
                fault(format!("{name}: volume {got}"));
            }
            let found = check(&body, &mut cx, Scope::Full).unwrap();
            if !found.is_clean() || !found.undecided.is_empty() {
                fault(format!("{name}: {:?} {:?}", found.list, found.undecided));
            }
        }
    }
    out
}

const K3: Vec3 = Vec3::new(0.6, -0.8, 0.0);
const K7: Vec3 = Vec3::new(0.48, -0.36, 0.8);

/// The corner `2.06e-5` to `2.4e-5` off the pole. Each case was a wrong body that checked clean
/// for at least one operation. The cube less the ball may be refused where the ball's pole
/// touches the cube's top inside the face (`TouchUnshared`); nothing else may.
#[test]
fn a_cube_s_corner_just_past_a_ball_s_pole_combines_with_it() {
    let mut bad = Vec::new();
    for (k, a, seam) in [
        (K3, 1.1e-5, 0.0),
        (K3, 1.2e-5, 0.7),
        (K7, 1.7e-5, 0.7),
        (K7, 2e-5, FRAC_PI_2),
    ] {
        bad.extend(wrong(k, a, seam).into_iter().filter(|w| {
            let touch = matches!(
                w.refusal,
                Some(BooleanError::Unsupported(
                    BooleanUnsupported::TouchUnshared { .. }
                ))
            );
            !(w.cube_less_ball && touch)
        }));
    }
    assert!(bad.is_empty(), "{}", told(&bad));
}

/// The seam at +x lies along the wall `y = 0` within the resolution and crosses its section at a
/// hair's angle. That crossing is not read yet, so the pair is refused; it was built wrong.
#[test]
fn a_ball_s_seam_along_the_corner_s_wall_is_refused_and_never_built_wrong() {
    for a in [1.7e-5, 2e-5] {
        let said = wrong(K7, a, 0.0);
        assert_eq!(said.len(), 12, "{}", told(&said));
        for w in said {
            assert!(w.said.contains("pcurve_loop_winds"), "{}", w.said);
        }
    }
}

/// Either side of the band: the corner at the pole within the resolution, and well clear of it.
#[test]
fn a_cube_s_corner_at_the_pole_or_clear_of_it_combines_as_before() {
    let mut bad = Vec::new();
    for (k, a, seam) in [(K3, 1e-6, 0.0), (K7, 8e-6, 0.0), (K3, 1e-4, 0.7)] {
        bad.extend(wrong(k, a, seam));
    }
    assert!(bad.is_empty(), "{}", told(&bad));
}
