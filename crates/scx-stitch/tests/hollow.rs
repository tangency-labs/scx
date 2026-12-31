// Written for solidcorex. Apache-2.0.
//! Closed sheets that lie in one another and touch (issue 3746). A hollow that touches the wall it
//! lies in, over an area, in a line or in a point, is refused, with the face where it touches: the
//! wall is of no thickness there, and the open pocket has other faces than the ones given. Clear of
//! the wall by a thousandth it is a hollow, and a solid may stand on the wall of the hollow it is in.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{NestingPending, StitchError, StitchUnsupported, Stitched, Want, stitch};
use scx_testkit::bodies::made;

mod common;
use common::*;

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::from_array(o), z, x).unwrap()
}

/// A box with a corner at `o` and its sides along the axes.
fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    turned(&frame(o, Vec3::Z, Vec3::X), size)
}

fn turned(f: &Frame, size: [f64; 3]) -> Brep {
    let size = size.map(Length::from_mm);
    made::block(f, size, &Document::default()).unwrap().body
}

/// A pin that stands on `o`, its seam towards `seam`.
fn pin(o: [f64; 3], seam: Vec3, r: f64, h: f64) -> Brep {
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    let f = frame(o, Vec3::Z, seam);
    made::cylinder(&f, r, h, &Document::default()).unwrap().body
}

/// A ball about `o`, its poles along `z` and its seam towards `seam`.
fn ball(o: [f64; 3], z: Vec3, seam: Vec3, r: f64) -> Brep {
    let f = frame(o, z, seam);
    let r = Length::from_mm(r);
    made::sphere(&f, r, &Document::default()).unwrap().body
}

/// `sheets` as they are, at an angle, and at that angle 1000 mm out.
fn placed(sheets: &[Brep]) -> [Vec<Brep>; 3] {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.7).unwrap();
    let away = Affine::translation(Vec3::new(600.0, -640.0, 480.0));
    let moved = |by: &[&Affine]| -> Vec<Brep> {
        let one = |b: &Brep| {
            let mut d = b.edit();
            for m in by {
                d.transform(m, &Document::default()).unwrap();
            }
            finish(d)
        };
        sheets.iter().map(one).collect()
    };
    [sheets.to_vec(), moved(&[&turn]), moved(&[&turn, &away])]
}

/// The faces of `bodies`, each its own sheet, the bodies in the order given.
fn apart(bodies: &[&Brep]) -> Vec<Brep> {
    bodies.iter().flat_map(|b| explode(b, |_| false)).collect()
}

/// `sheets` stitched each way there is to ask for a solid.
fn each_way(sheets: &[Brep]) -> [Result<Stitched, StitchError>; 3] {
    [
        (Want::Solid, Proofs::Prove),
        (Want::Closed, Proofs::Prove),
        (Want::Solid, Proofs::Sample),
    ]
    .map(|(want, proofs)| {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        stitch(&refs(sheets), want, &mut cx)
    })
}

/// `inner` in `outer` is refused, whichever's faces come first and wherever they stand, and the face
/// named is one of the inner's that reaches the place `at`, where the two touch.
fn refused(case: &str, outer: &Brep, inner: &Brep, at: [f64; 3]) {
    for (first, second, inner_first) in [(outer, inner, false), (inner, outer, true)] {
        let sheets = apart(&[first, second]);
        for (place, stood) in placed(&sheets).iter().enumerate() {
            let case = format!("{case}, inner first {inner_first}, place {place}");
            for got in each_way(stood) {
                let Err(StitchError::Unsupported(StitchUnsupported::Nesting {
                    operand,
                    why: NestingPending::Touching,
                    ..
                })) = got
                else {
                    panic!("{case}: {:?}", got.map(|_| "made"));
                };
                let k = operand.index();
                assert_eq!(k < first.faces().count(), inner_first, "{case}: sheet {k}");
                // read where the sheets lie along the axes: a turned face's box is wide
                let bx = sheets[k].faces().next().unwrap().bounding_box().unwrap();
                let far = bx.min_distance_to_point(Point3::from_array(at));
                assert!(far < 1e-6, "{case}: sheet {k} is {far} from the touch");
            }
        }
    }
}

/// `inner` in `outer` is a hollow, whichever's faces come first and wherever they stand.
fn hollow(case: &str, outer: &Brep, inner: &Brep, want: f64) {
    for bodies in [[outer, inner], [inner, outer]] {
        for stood in placed(&apart(&bodies)) {
            for got in each_way(&stood) {
                let body = got.unwrap_or_else(|e| panic!("{case}: {e}")).done.body;
                assert_eq!(regions(&body), (1, 1), "{case}");
                assert_solid(&body, want);
            }
        }
    }
}

const LOW: [f64; 3] = [20.0, 20.0, 10.0];

/// A box and a pin with a face on a wall, from inside: 3500 and 3748.67 mm³ of one solid with a void
/// came out, the void open to the outside.
#[test]
fn a_hollow_with_a_face_on_the_wall_is_refused() {
    let low = block([0.0; 3], LOW);
    let size = [10.0, 10.0, 5.0];
    refused(
        "front",
        &low,
        &block([5.0, 0.0, 2.0], size),
        [10.0, 0.0, 4.0],
    );
    hollow(
        "a thousandth behind the front",
        &low,
        &block([5.0, 0.001, 2.0], size),
        3500.0,
    );
    // 1000 - 216 = 784 is the material, but the wall at x = 10 is 10 - (4 + 6) = 0 thick: the pocket
    // is open there (`a_pocket_the_stitch_refuses_is_open_by_the_boolean` in scx-boolean)
    let ten = block([0.0; 3], [10.0; 3]);
    let six = |x: f64| block([x, 2.0, 2.0], [6.0; 3]);
    refused("six in ten", &ten, &six(4.0), [10.0, 5.0, 5.0]);
    hollow("six in ten, clear", &ten, &six(3.999), 784.0);
    let on = |z: f64| pin([10.0, 10.0, z], Vec3::X, 4.0, 5.0);
    refused("pin on the floor", &low, &on(0.0), [10.0, 10.0, 0.0]);
    hollow("pin off the floor", &low, &on(0.001), 4000.0 - 80.0 * PI);
    let round = pin([0.0; 3], Vec3::X, 10.0, 10.0);
    let off = |z: f64| pin([1.0, 2.0, z], Vec3::X, 4.0, 5.0);
    refused("pin in a pin", &round, &off(0.0), [1.0, 2.0, 0.0]);
    hollow(
        "pin in a pin, off the floor",
        &round,
        &off(0.001),
        920.0 * PI,
    );
}

/// Touching in a line, asked at its lower end: a box's edge on a plane, a pin on a plane, and a pin
/// in a round wall, with the seam of either on the line or away from it.
#[test]
fn a_hollow_that_touches_the_wall_in_a_line_is_refused() {
    let low = block([0.0; 3], LOW);
    let edge = |y: f64| {
        let x = Vec3::new(1.0, 1.0, 0.0);
        turned(&frame([10.0, y, 2.0], Vec3::Z, x), [5.0; 3])
    };
    refused("edge", &low, &edge(0.0), [10.0, 0.0, 2.0]);
    hollow("edge, clear", &low, &edge(0.001), 4000.0 - 125.0);
    for seam in [-Vec3::Y, Vec3::Y, Vec3::X] {
        let on = |y: f64| pin([10.0, 4.0 + y, 2.0], seam, 4.0, 5.0);
        let case = format!("pin on a plane, seam {seam:?}");
        refused(&case, &low, &on(0.0), [10.0, 0.0, 2.0]);
        hollow(&case, &low, &on(0.001), 4000.0 - 80.0 * PI);
        for outer in [-Vec3::Y, Vec3::X] {
            let round = pin([0.0; 3], outer, 10.0, 10.0);
            let on = |y: f64| pin([0.0, y - 6.0, 2.0], seam, 4.0, 5.0);
            let case = format!("pin in a round wall, seams {seam:?} and {outer:?}");
            if seam == -Vec3::Y && outer == -Vec3::Y {
                // the two seams lie on each other, on the line of the touch: four uses of one line.
                // The joins find no solid there, before anything is asked of the walls, and leave the
                // sheet where one will do
                for bodies in [[&round, &on(0.0)], [&on(0.0), &round]] {
                    let [solid, closed, sampled] = each_way(&apart(&bodies));
                    assert!(solid.is_err() && sampled.is_err(), "{case}");
                    let sheet = closed.unwrap_or_else(|e| panic!("{case}: {e}")).done.body;
                    assert_eq!(regions(&sheet), (0, 0), "{case}");
                }
            } else {
                refused(&case, &round, &on(0.0), [0.0, -10.0, 2.0]);
            }
            hollow(&case, &round, &on(0.001), 920.0 * PI);
        }
    }
}

/// Touching in a point: a box's corner and a ball on a plane, and a ball in a ball, with the seam, a
/// pole or neither on the point.
#[test]
fn a_hollow_that_touches_the_wall_in_a_point_is_refused() {
    let low = block([0.0; 3], LOW);
    // a cube on its corner: the three edges there go up alike
    let tilted = |z: f64| {
        let (out, up) = ((2.0_f64 / 3.0).sqrt(), (1.0_f64 / 3.0).sqrt());
        let leg = |x: f64, y: f64| Vec3::new(x * out, y * out, up);
        let f = frame([10.0, 10.0, z], leg(1.0, 0.0), leg(-0.5, 0.75_f64.sqrt()));
        turned(&f, [4.0; 3])
    };
    refused("corner", &low, &tilted(0.0), [10.0, 10.0, 0.0]);
    hollow("corner, clear", &low, &tilted(0.001), 4000.0 - 64.0);
    for (z, seam) in [
        (Vec3::Z, -Vec3::Y),
        (Vec3::Z, Vec3::Y),
        (Vec3::Z, Vec3::X),
        (Vec3::Y, Vec3::X),
    ] {
        let on = |y: f64| ball([10.0, 3.0 + y, 5.0], z, seam, 3.0);
        let case = format!("ball on a plane, pole {z:?}, seam {seam:?}");
        refused(&case, &low, &on(0.0), [10.0, 0.0, 5.0]);
        hollow(&case, &low, &on(0.001), 4000.0 - 36.0 * PI);
        let round = ball([0.0; 3], Vec3::Z, Vec3::X, 10.0);
        let on = |y: f64| ball([0.0, y - 7.0, 0.0], z, seam, 3.0);
        let case = format!("ball in a ball, pole {z:?}, seam {seam:?}");
        refused(&case, &round, &on(0.0), [0.0, -10.0, 0.0]);
        hollow(&case, &round, &on(0.001), 4.0 / 3.0 * PI * 973.0);
    }
}

/// A solid in a hollow may stand on its wall: two solids and the void between them, as before.
#[test]
fn a_solid_may_stand_on_the_wall_of_the_hollow_it_is_in() {
    let bodies = [
        block([0.0; 3], LOW),
        block([5.0, 5.0, 2.0], [10.0, 10.0, 6.0]),
        block([8.0, 8.0, 2.0], [3.0; 3]),
    ];
    for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        for stood in placed(&apart(&order.map(|k| &bodies[k]))) {
            for got in each_way(&stood) {
                let body = got.unwrap_or_else(|e| panic!("{order:?}: {e}")).done.body;
                assert_eq!(regions(&body), (2, 1), "{order:?}");
                assert_solid(&body, 4000.0 - 600.0 + 27.0);
            }
        }
    }
}
