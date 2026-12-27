// Written for solidcorex. Apache-2.0.
//! A cap can carry its round farther than the sharp edge would go.
#![allow(clippy::unwrap_used)]

use crate::sc_b12::{block, cut, face_at, fillet, mm, sound, sphere, vol, with_cx};
use scx_local::Motion;
use scx_num::vector3d::Vec3;
use scx_offset::direct;

#[test]
fn the_recess_still_cuts_the_round_after_it_loses_the_sharp_edge() {
    let stock = block([-10., -12.1, -9.], [20., 24., 18.]);
    let notch = cut(&stock, &sphere([6., 5., 8.], 7.));
    let b = fillet(&notch, &[[9., 11.9, 9.]], 0.25);
    let cap = face_at(&b, [9.5, 11., 9.]);
    let k = 0.25 * core::f64::consts::FRAC_1_SQRT_2;
    let on_round = |d: f64| [9.5, 11.65 + k, 8.75 + k + d];
    let rim = face_at(&b, on_round(0.));
    // At 0.3 the sharp edge misses the sphere, but the entire circular
    // section of the round still projects into its disk.
    let d = 0.3;
    assert!(scx_num::fmath::hypot(6.9, 1. + d) > 7.);
    assert!(scx_num::fmath::hypot(6.65, 0.75 + d) + 0.25 < 7.);
    let moved = with_cx(|cx| {
        let drag = direct::prepare(&b, &[cap], cx).unwrap();
        drag.apply(Motion::Offset(mm(d)), cx).unwrap()
    });
    sound("raised", &moved.body);
    let picked = face_at(&moved.body, [9.5, 11., 9. + d]);
    assert_eq!(moved.changes.faces.kept(cap), vec![picked]);
    assert_eq!(
        moved.changes.faces.kept(rim),
        vec![face_at(&moved.body, on_round(d))]
    );
    // The part on the far side of the recess stayed at the original level.
    face_at(&moved.body, [-5., 10., 9.]);
    let back = with_cx(|cx| {
        let drag = direct::prepare(&moved.body, &[picked], cx).unwrap();
        drag.apply(Motion::Translate(-Vec3::Z * d), cx).unwrap()
    });
    sound("returned", &back.body);
    assert!((vol(&back.body) - vol(&b)).abs() < 1e-7);
}
