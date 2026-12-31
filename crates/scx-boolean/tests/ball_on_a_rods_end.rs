// Written for solidcorex. Apache-2.0.
//! A ball about the middle of a rod's end, a hair wider or narrower than the rod (PF12791).
//!
//! A ball `d` wider crosses the rod's wall in the circle `sqrt(2 r d)` below the end, 1e-4 for a radius
//! of 5 and 1e-9. The seams of both were read as touching at the end instead, and the circle ran round
//! the ball uncut: `Defect(Loops)`, or `Defect(Trace)` with the circle a little over the resolution from
//! the rim. The strip of the wall between the two is a real one: the body keeps it, with an edge at the
//! circle. A ball `d` narrower lies under the wall by `d` at the rim, and the rod less that ball was
//! refused; the lip is thinner than the resolution and goes, with a warning.
//!
//! Volumes by hand: the part of the ball in the rod is the wall's own disc down to the circle and the
//! ball's cap below it.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder, sphere};
use scx_testkit::relations::{moved, scaled};

/// Where the two bodies stand.
#[derive(Debug, Clone, Copy)]
enum Place {
    Origin,
    Far,
    Tilted,
}

impl Place {
    fn frame(self, up: f64, seam: f64, lean: f64) -> Frame {
        let (z, x, y) = match self {
            Self::Tilted => (
                Vec3::new(1.0, 2.0, 2.0) / 3.0,
                Vec3::new(2.0, 1.0, -2.0) / 3.0,
                Vec3::new(-2.0, 2.0, -1.0) / 3.0,
            ),
            _ => (Vec3::Z, Vec3::X, Vec3::Y),
        };
        let from = match self {
            Self::Far => Point3::new(5000.0, 2500.0, 0.0),
            _ => Point3::ORIGIN,
        };
        let out = x * seam.cos() + y * seam.sin();
        Frame::new(
            from + z * up,
            z * lean.cos() + out * lean.sin(),
            out * lean.cos() - z * lean.sin(),
        )
        .unwrap()
    }
}

/// A rod of `radius` and `height` and a ball `wider`, its middle in the middle of the rod's end; the
/// ball's seam `seam` radians from the rod's.
#[derive(Debug, Clone, Copy)]
struct Pair {
    radius: f64,
    height: f64,
    wider: f64,
    seam: f64,
    /// The ball's poles leant this far from the rod's axis, towards its seam.
    lean: f64,
    place: Place,
}

impl Pair {
    /// The volumes of the rod, of the ball and of what they share.
    fn volumes(&self) -> [f64; 3] {
        let (r, ball) = (self.radius, self.radius + self.wider);
        let down = (self.wider * (r + ball)).max(0.0).sqrt();
        let cap = PI * (ball * ball * (ball - down) - (ball.powi(3) - down.powi(3)) / 3.0);
        [
            PI * r * r * self.height,
            4.0 / 3.0 * PI * ball.powi(3),
            PI * r * r * down + cap,
        ]
    }

    /// The pair joined, cut and shared, in both proof modes: each at the volume by hand to 1e-9 of it,
    /// with nothing found by a full check.
    fn holds(&self) {
        let doc = Document::default();
        let mm = Length::from_mm;
        let rod = cylinder(
            &self.place.frame(0.0, 0.0, 0.0),
            mm(self.radius),
            mm(self.height),
            &doc,
        )
        .unwrap()
        .body;
        let ball = sphere(
            &self.place.frame(self.height, self.seam, self.lean),
            mm(self.radius + self.wider),
            &doc,
        )
        .unwrap()
        .body;
        let [r, b, both] = self.volumes();
        for (op, want) in [
            (BooleanOp::Union, r + b - both),
            (BooleanOp::Subtract, r - both),
            (BooleanOp::Intersect, both),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{self:?} {op:?} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = boolean(&rod, &ball, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
                    .body;
                let found = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
                assert!(
                    found.is_clean() && found.undecided.is_empty(),
                    "{tag}: {:?} {:?}",
                    found.list,
                    found.undecided
                );
                let got = volume(&done);
                assert!((got - want).abs() <= 1e-9 * want, "{tag}: {got} for {want}");
            }
        }
    }
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The ball 1e-9 wider, on four rods, the seams together and a radian apart, at the origin, far off
/// and tilted.
#[test]
fn a_rod_and_a_ball_a_hair_wider_on_its_end() {
    for radius in [0.7, 5.0, 7.3, 250.0] {
        for seam in [0.0, 1.0] {
            for place in [Place::Origin, Place::Far, Place::Tilted] {
                Pair {
                    radius,
                    height: 3.0 * radius + 1e-4,
                    wider: 1e-9,
                    seam,
                    lean: 0.0,
                    place,
                }
                .holds();
            }
        }
    }
}

/// The circle 1.2e-5 below the rim, a little over the resolution.
#[test]
fn a_ball_that_crosses_the_rod_just_over_the_resolution_below_its_rim() {
    for seam in [0.0, 1.0] {
        for place in [Place::Origin, Place::Tilted] {
            Pair {
                radius: 5.0,
                height: 15.000_012,
                wider: 1.44e-11,
                seam,
                lean: 0.0,
                place,
            }
            .holds();
        }
    }
}

/// Up to the resolution, at it and past it.
#[test]
fn a_ball_as_much_wider_as_the_resolution() {
    for wider in [1e-7, 9e-6, 1e-5, 1.1e-5] {
        for seam in [0.0, 1.0] {
            Pair {
                radius: 5.0,
                height: 15.0,
                wider,
                seam,
                lean: 0.0,
                place: Place::Origin,
            }
            .holds();
        }
    }
}

/// The lip of the rod about a narrower ball is under the resolution, and goes.
#[test]
fn a_ball_a_hair_narrower_than_the_rod() {
    for wider in [-1e-9, -9e-6] {
        for seam in [0.0, 1.0] {
            Pair {
                radius: 5.0,
                height: 15.0,
                wider,
                seam,
                lean: 0.0,
                place: Place::Origin,
            }
            .holds();
        }
    }
}

/// The ball's poles leant over, and laid down so that one is on the rim.
#[test]
fn a_ball_a_hair_wider_with_its_poles_leant() {
    for (radius, wider) in [(0.7, 1e-9), (5.0, 1e-9), (5.0, 9e-6)] {
        for lean in [0.4, core::f64::consts::FRAC_PI_2] {
            Pair {
                radius,
                height: 3.0 * radius,
                wider,
                seam: 0.3,
                lean,
                place: Place::Origin,
            }
            .holds();
        }
    }
}

/// The first body `op` makes of `a` and `b`, or its error; a body with nothing found by a full check.
fn made(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    proofs: Proofs,
    tag: &str,
) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?.body;
    let found = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean() && found.undecided.is_empty(),
        "{tag}: {:?} {:?}",
        found.list,
        found.undecided
    );
    Ok(done)
}

/// The lower half of a ball a hundred billionth wider, its own rim on the rod's: the circle lies
/// 1.00000004e-5 below, past the resolution by less than the rounding two places are held to be one in.
/// Where the circle and the rim end in the same two corners, the ball's strip between them is one edge held
/// twice, and the join is refused by name; with the seams together, or 2.3 apart, they do not, and it builds.
/// Both orders, and the neighbours a little wider, which build at every seam.
#[test]
fn half_a_ball_whose_circle_is_the_resolution_below_the_rim() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let (radius, height) = (5.0, 15.0001);
    let frame = |up: f64, seam: f64| Place::Origin.frame(up, seam, 0.0);
    let rod = cylinder(&frame(0.0, 0.0), mm(radius), mm(height), &doc)
        .unwrap()
        .body;
    let under = Frame::new(Point3::new(-10.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let under = block(&under, [mm(20.0), mm(20.0), mm(height)], &doc)
        .unwrap()
        .body;
    for wider in [1e-11, 1.44e-11, 1e-9] {
        for seam in [0.0, 0.863, 1.5, 2.3] {
            let whole = Pair {
                radius,
                height,
                wider,
                seam,
                lean: 0.0,
                place: Place::Origin,
            };
            let ball = sphere(&frame(height, seam), mm(radius + wider), &doc)
                .unwrap()
                .body;
            let tag = format!("{whole:?}");
            let half = made(&ball, &under, BooleanOp::Intersect, Proofs::Prove, &tag).unwrap();
            let [r, b, both] = whole.volumes();
            for (op, want, turned) in [
                (BooleanOp::Union, r + 0.5 * b - both, true),
                (BooleanOp::Subtract, r - both, false),
                (BooleanOp::Intersect, both, true),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for swap in [false, turned] {
                        let tag = format!("{whole:?} {op:?} {proofs:?} {swap}");
                        let (x, y) = if swap { (&half, &rod) } else { (&rod, &half) };
                        match made(x, y, op, proofs, &tag) {
                            Ok(body) => {
                                let got = volume(&body);
                                assert!((got - want).abs() <= 1e-9 * want, "{tag}: {got}");
                            }
                            Err(BooleanError::Refused(BooleanRefusal::ThinnerThanResolution {
                                ..
                            })) if op == BooleanOp::Union
                                && wider < 1.4e-11
                                && [0.863, 1.5].contains(&seam) => {}
                            Err(e) => panic!("{tag}: {e:?}"),
                        }
                    }
                }
            }
        }
    }
}

/// The ball's surface, its poles leant off the rod's axis, or the rod's wall drawn in two faces by a plane
/// through the rod's axis: the edges between them have the one surface on both sides as its seam does, and
/// cross the other where the two surfaces do.
#[test]
fn a_ball_a_hair_wider_and_either_surface_drawn_in_two_faces() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let pair = Pair {
        radius: 5.0,
        height: 15.0,
        wider: 1e-9,
        seam: 0.3,
        lean: 0.5,
        place: Place::Origin,
    };
    let own = [
        Place::Origin.frame(0.0, 0.0, 0.0),
        Place::Origin.frame(15.0, 0.3, 0.5),
    ];
    let rod = cylinder(&own[0], mm(5.0), mm(15.0), &doc).unwrap().body;
    let ball = sphere(&own[1], mm(5.0 + 1e-9), &doc).unwrap().body;
    let drawn = |body: &Brep, own: &Frame, round: fn(&Surface) -> bool| {
        let (sin, cos) = 0.8_f64.sin_cos();
        let across = own.x().as_vec() * cos + own.y().as_vec() * sin;
        let by = Frame::new(own.origin(), across, own.z().as_vec()).unwrap();
        let by = Surface::Plane(Plane::new(by));
        let faces: Vec<_> = body
            .faces()
            .filter(|f| round(f.surface()))
            .map(scx_brep::Face::id)
            .collect();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = split_faces(body, &faces, &[Tool::Surface(&by)], &mut cx)
            .unwrap()
            .body;
        assert!(done.faces().count() > body.faces().count());
        done
    };
    let rod_drawn = drawn(&rod, &own[0], |s| matches!(s, Surface::Cylinder(_)));
    let ball_drawn = drawn(&ball, &Place::Origin.frame(15.0, 0.3, 0.0), |s| {
        matches!(s, Surface::Sphere(_))
    });
    let [r, b, both] = pair.volumes();
    for (name, x, y) in [("rod", &rod_drawn, &ball), ("ball", &rod, &ball_drawn)] {
        for (op, want) in [
            (BooleanOp::Union, r + b - both),
            (BooleanOp::Subtract, r - both),
            (BooleanOp::Intersect, both),
        ] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let tag = format!("{name} {op:?} {proofs:?}");
                let got = volume(&made(x, y, op, proofs, &tag).unwrap());
                assert!((got - want).abs() <= 1e-9 * want, "{tag}: {got} for {want}");
            }
        }
    }
}

/// A slice of a ball of 5 between two planes through its middle, `wide` apart at its widest. The ball's poles
/// and its seam lie off the slice, whose round face has two edges alone.
fn slice(wide: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut ball = sphere(&Place::Origin.frame(0.0, 0.5 * PI, -1.3), mm(5.0), &doc)
        .unwrap()
        .body;
    for (turn, kept) in [(0.0, 1.0), (wide / 5.0, -1.0)] {
        // what is kept lies on the side `kept` of the plane whose normal is Y turned by `turn` towards Z
        let up = (Vec3::Y * f64::cos(turn) + Vec3::Z * f64::sin(turn)) * kept;
        let corner = Point3::ORIGIN - Vec3::X * 10.0 - up.cross(Vec3::X) * 10.0;
        let side = Frame::new(corner, up, Vec3::X).unwrap();
        let side = block(&side, [mm(20.0), mm(20.0), mm(10.0)], &doc)
            .unwrap()
            .body;
        ball = boolean(&ball, &side, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body;
    }
    ball
}

/// A slice of a ball made at a hundred times its size and scaled down is 5e-6 at its widest, its round face
/// an operand's own: a block joined far from it does not refuse it, and it stays as it came.
#[test]
fn an_operands_own_thin_slice_of_a_ball_stays() {
    let mm = Length::from_mm;
    let doc = Document::default();
    let own = moved(&slice(5e-4), &scaled("a hundredth", 0.01)).unwrap();
    assert_eq!((own.faces().count(), own.edges().count()), (3, 3));
    let far = Frame::new(Point3::new(20.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let far = block(&far, [mm(1.0), mm(1.0), mm(1.0)], &doc).unwrap().body;
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for (x, y) in [(&own, &far), (&far, &own)] {
        let both = boolean(x, y, BooleanOp::Union, &mut cx).unwrap().body;
        assert_eq!(both.faces().count(), own.faces().count() + 6);
        assert!((volume(&both) - 1.0).abs() <= 1e-7, "{}", volume(&both));
    }
}
