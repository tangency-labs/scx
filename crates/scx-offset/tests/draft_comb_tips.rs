// Written for solidcorex. Apache-2.0.
//! The tips of a comb's teeth drafted (row `PF5816`): the faces beside every tip (the comb's
//! top and bottom, one face with all the teeth on it) are looked at for pockets once, not once
//! per tip, and the draft is the closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::fmath;
use scx_num::vector3d::UnitVec3;
use scx_surface::Plane;

use crate::sc_b12::{extrude_xy, faces_at, frame, polygon, sound, vol, with_cx};

/// A spine `4n x 4 x 2` with `n` teeth `2` wide and `1` long at pitch `4` along its back,
/// each tip drafted `a` about the bottom, pull `+z`. Each tip leans in by `z tan a` at
/// height `z`, taking `2 * (2² / 2) tan a = 4 tan a` from each tooth's `2 x 1 x 2`:
/// `V = n (4·4·2 + 2·1·2 - 4 tan a)`. The draft changes no topology: `4n + 6` faces.
#[test]
fn the_tips_of_a_fifty_tooth_comb_drafted() {
    let n = 50usize;
    let mut pts = vec![[0.0, 0.0], [4.0 * n as f64, 0.0], [4.0 * n as f64, 4.0]];
    for i in (0..n).rev() {
        let x = 4.0 * i as f64;
        pts.extend([
            [x + 3.0, 4.0],
            [x + 3.0, 5.0],
            [x + 1.0, 5.0],
            [x + 1.0, 4.0],
        ]);
    }
    pts.push([0.0, 4.0]);
    let comb = extrude_xy(polygon(&pts), 0.0, 2.0);
    let picks: Vec<[f64; 3]> = (0..n).map(|i| [4.0 * i as f64 + 2.0, 5.0, 1.0]).collect();
    let tips = faces_at(&comb, &picks);
    assert_eq!(tips.len(), n);
    let a = 5.0 * core::f64::consts::PI / 180.0;
    let neutral = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let pull = UnitVec3::Z;
    let d = with_cx(|cx| {
        scx_offset::draft_faces(
            &comb,
            &tips,
            &neutral,
            pull,
            scx_local::DraftAngle::FromPull(a),
            cx,
        )
    })
    .unwrap()
    .body;
    let want = n as f64 * (36.0 - 4.0 * fmath::tan(a));
    let got = vol(&d);
    // the volume to 1e-12 relative; 1e-10 leaves room for the sum over 206 faces
    assert!((got - want).abs() <= 1e-10 * want, "{got} vs {want}");
    assert_eq!(d.faces().len(), 4 * n + 6);
    sound("comb/50", &d);
}
