// Written for solidcorex. Apache-2.0.

//! Row `PF8587`: every rim arc of a ball standing off a cube's middle, rounded in one blend (the
//! case lab's `box_sphere_cap`): the circles stand at unequal distances from the ball's centre
//! and their rounds run into each other.
//!
//! The part is the cube of half side 10 about the origin and a ball in common. Truth: the solid is
//! star-shaped about the ball's centre, its reach along a direction the least of the ball's, the
//! six planes' and each circle's round alone, so the volume is one integral of the cube of that
//! reach over all directions, taken by three-point Gauss across 4000 and 8000 bands of height
//! and evenly round, apart from any kernel. Its two values are the error each case allows.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cube and the ball of radius `r` about `(x, y, 0)` in common, every circle's arc beside a
/// plane rounded by `s`.
fn rounded(proofs: Proofs, r: f64, [x, y]: [f64; 2], s: f64) -> Result<Blended, InsertError> {
    under(proofs, |cx| {
        let corner = Frame::new(Point3::new(-10.0, -10.0, -10.0), Vec3::Z, Vec3::X).unwrap();
        let cube = scx_make::block(&corner, [mm(20.0); 3], cx).unwrap().body;
        let at = Frame::new(Point3::new(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&at, mm(r), cx).unwrap().body;
        let part = boolean(&cube, &ball, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let ask = BlendAsk {
            edges: rims(&part),
            size: Size::Radius(mm(s)),
            section: Section::Circle,
        };
        blend(&part, &[ask], cx)
    })
}

/// The circles' arcs with a plane on one side.
fn rims(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && e
                .fins()
                .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Plane(_)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn is_right(got: &Blended, (truth, within): (f64, f64), faces: usize, what: &str) {
    let out = &got.done.body;
    let v = volume(
        out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - truth).abs() <= within, "{what}: {v} against {truth}");
    assert_eq!(out.faces().len(), faces, "{what}");
    let full = under(Proofs::Sample, |cx| {
        scx_check::check(out, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
}

/// A ball of 11 whose circles on `+x` and `+y` cross close to the cube's edge: the ball's own seam
/// runs over the rail of the `+x` round, and touches the round there. Whether that touch rounded
/// into the round's face or past its end decided the blend, so single places failed between
/// others that built, and which ones moved from build to build. Four planes, four rounds and
/// the ball.
#[test]
fn the_balls_seam_over_a_rounds_rail_builds_at_every_place_along_it() {
    let cases = [
        ([1.5, 3.0], 4_822.100_155),
        ([1.531_2, 3.0], 4_817.296_983),
        ([1.531_25, 3.0], 4_817.289_245),
        ([1.531_3, 3.0], 4_817.281_507),
        ([1.54, 3.0], 4_815.933_157),
        ([1.531_25, 2.99], 4_819.549_669),
        ([1.531_25, 3.02], 4_812.755_561),
    ];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (at, truth) in cases {
            let what = format!("{proofs:?} {at:?}");
            let got = rounded(proofs, 11.0, at, 0.5).unwrap_or_else(|e| panic!("{what}: {e}"));
            is_right(&got, (truth, 5e-6), 9, &what);
        }
    }
}

/// Larger rounds at a ball of 15, up to three circles' rounds meeting in creases over a corner of
/// the ball. Under Prove the full check leaves four places of the second undecided, so it is
/// asked for under Sample alone here.
#[test]
fn unequal_rounds_that_use_the_edges_up_meet_in_creases() {
    let got = rounded(Proofs::Prove, 15.0, [1.25, 3.0], 1.5).unwrap();
    is_right(&got, (7_546.631_35, 1e-4), 22, "Prove, 1.25 and 3 off");
    let got = rounded(Proofs::Sample, 15.0, [1.25, 3.0], 1.5).unwrap();
    is_right(&got, (7_546.631_35, 1e-4), 22, "Sample, 1.25 and 3 off");
    let got = rounded(Proofs::Sample, 15.0, [2.0, 0.0], 1.6625).unwrap();
    is_right(&got, (7_764.352_8, 1e-4), 31, "Sample, 2 off");
}
