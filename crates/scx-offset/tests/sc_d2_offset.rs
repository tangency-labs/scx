// Written for solidcorex. Apache-2.0.
//! Solidcore's chamfer-offset tests (`solidcore-blend/src/kernel_tests/
//! blend_fillet_section_definition_box.rs`, SolidCraft 22d4cd3e4c, row PF5057 batch D2) as a
//! scx shell test. The pin's tests bound a curve against the offset of `wr698`'s chamfer by
//! its definition, the gap check of the loops of a shell over it (tangency-labs/solidcraft
//! #20432, #31252); here the shell itself, inside and outside, is held to the full check and
//! to its volume by an integral with no kernel.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_num::fmath;
use scx_offset::{Join, shell};

use crate::sc_b11::{block, chamfer, cylinder, mm, shelled, sound, union, vol, with_cx};

/// `wr698`'s body (a 60 x 40 x 10 plate and a pipe of radius 10, 60 long, from `(0, 20, 16)`
/// along `(cos 4°, 0, -sin 4°)`) with the pipe's root on the plate's top chamfered 2.
fn wr698_chamfered() -> scx_brep::Brep {
    let (s, c) = (fmath::sin(4f64.to_radians()), fmath::cos(4f64.to_radians()));
    let plate = block([0.0, 0.0, 0.0], [60.0, 40.0, 10.0]);
    let pipe = cylinder([0.0, 20.0, 16.0], [c, 0.0, -s], 10.0, 60.0);
    let b = union(&plate, &pipe);
    // the root at x = 30 on the plate's top: (30, y, 10) at distance 10 from the axis
    let along = 30.0 * c + 6.0 * s;
    let y = 20.0 + (100.0 - 936.0 + along * along).sqrt();
    chamfer(&b, &[[30.0, y, 10.0]], 2.0)
}

/// `blend_fillet_section_definition_box.rs::a_curve_on_a_chamfers_offset_is_bounded_from_its_definition`
/// and `::a_curve_on_a_chamfers_offset_to_the_end_of_its_net_is_bounded_from_its_definition`:
/// `wr698`'s chamfered body shelled closed, 0.5 inside and 0.5 outside, its wall's loops over
/// the chamfer's offset bridged: each builds a sound solid of two shells. Its volume is an
/// integral with no kernel of the chamfer held 2 along both faces at every station (row
/// `PF1992`), good to 5e-5. The pin's, 4125.929485 inside and 4348.082542 outside, are of the
/// chamfer of one ball for the whole root; the same integral with that ball gives them to 2.4e-5.
#[test]
fn a_chamfered_root_shells_to_the_pins_wall() {
    let body = wr698_chamfered();
    for (t, truth) in [(0.5, 4_121.800_413_2), (-0.5, 4_343.930_937_6)] {
        let case = if t > 0.0 {
            "wall 0.5 inside"
        } else {
            "wall 0.5 outside"
        };
        let made = if t > 0.0 {
            shelled(&body, &[], t).unwrap()
        } else {
            with_cx(|cx| shell(&body, &[], mm(-t), Join::Extend, cx))
                .unwrap()
                .body
        };
        sound(case, &made);
        let v = vol(&made);
        assert!((v - truth).abs() <= 5e-5, "{case}: {v} against {truth}");
    }
}
