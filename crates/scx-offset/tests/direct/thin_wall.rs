// Written for solidcorex. Apache-2.0.
//! A boss's top turned until its far wall is about the resolution high.
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};

/// A wall 1e-5 high by the numbers may be a rounding less in space, where the check of a body reads it: the
/// turn is refused there or gives a clean body, and never one with a finding. One of 2e-5 is built.
#[test]
fn a_top_turned_down_to_a_wall_of_the_resolution_leaves_no_finding() {
    let doc = Document::default();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        // the plate's side goes on into the boss's at y = 10
        let plate = scx_make::block(&frame(-8., -6., -4.), [mm(26.), mm(16.), mm(4.)], cx);
        let boss = scx_make::block(&frame(0., 0., 0.), [mm(10.); 3], cx);
        let (plate, boss) = (plate.unwrap().body, boss.unwrap().body);
        let body = scx_boolean::boolean(&plate, &boss, scx_boolean::BooleanOp::Union, cx);
        let body = body.unwrap().body;
        let lid = top(&body);
        for (left, built) in [(1e-5, false), (2e-5, true)] {
            for y in [0., 10.] {
                let motion = Motion::Rotate {
                    point: Point3::new(5., y, 10.),
                    axis: if y > 0. { Vec3::X } else { -Vec3::X }
                        .normalized()
                        .unwrap(),
                    angle: scx_num::fmath::atan2(10. - left, 10.),
                };
                match scx_local::move_faces(&body, &[lid], motion, cx) {
                    Ok(made) => {
                        let want = 26. * 16. * 4. + 50. * (10. + left);
                        let got = valid(&made.body, cx);
                        assert!((got - want).abs() < 1e-7, "{left} {y}: {got} {want}");
                    }
                    Err(e) => assert!(!built, "{left} {y}: {e:?}"),
                }
            }
        }
    }
}
