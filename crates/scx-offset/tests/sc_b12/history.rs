// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/src/modify_history_tests.rs` shell, offset and thicken tests
//! (batch B12), as scx library calls. The face and edge histories those tests read are the
//! app's record of the operation; what is ported is the geometry each history names: the
//! volume, where the faces went, and the refusals.

use core::f64::consts::PI;
use scx_num::fmath;

use scx_offset::{OffsetError, Thicken};

use super::{
    at, block, circle, cut, cylinder, extrude_in, extrude_xy, face_at, mm, offset_at, patch_in,
    polygon, rel, shelled, solid_shells, sound, span_of, thick, vol,
};

/// The modify-history tests' cube.
fn cube() -> scx_brep::Brep {
    block([0.0; 3], [40.0, 30.0, 20.0])
}

/// The L-shaped prism (not convex), 20 high.
fn ell() -> scx_brep::Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [40.0, 0.0],
            [40.0, 15.0],
            [15.0, 15.0],
            [15.0, 30.0],
            [0.0, 30.0],
        ]),
        0.0,
        20.0,
    )
}

fn square(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<scx_planar::Segment> {
    polygon(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
}

/// `shell_lines_the_walls_with_offsets`: the cube shelled 2 open at the top leaves a cavity 36
/// by 26 by 18, its five walls the planes 2 inside the faces they line.
#[test]
fn shell_lines_the_walls_with_offsets() {
    let r = shelled(&cube(), &[[20.0, 15.0, 20.0]], 2.0).unwrap();
    let v = vol(&r);
    assert!((v - (24000.0 - 36.0 * 26.0 * 18.0)).abs() < 1e-6, "{v}");
    sound("open box", &r);
    // the five inner walls, one each, and the rim: 6 outer faces less the top, 5 walls, 1 rim
    assert_eq!(r.faces().len(), 11);
    for q in [
        [2.0, 15.0, 10.0],
        [38.0, 15.0, 10.0],
        [20.0, 2.0, 10.0],
        [20.0, 28.0, 10.0],
        [20.0, 15.0, 2.0],
    ] {
        face_at(&r, q);
    }
}

/// `offset_moves_a_face`: the L's top moved up 3 makes it 23 high over its 825 plan; moved
/// down its whole height leaves nothing behind it, refused.
#[test]
fn offset_moves_a_face() {
    let b = ell();
    let r = offset_at(&b, &[([5.0, 5.0, 20.0], 3.0)]).unwrap();
    let v = vol(&r);
    assert!((v - 825.0 * 23.0).abs() < 1e-6, "{v}");
    assert_eq!(r.faces().len(), b.faces().len());
    sound("raised L", &r);
    let e = offset_at(&b, &[([5.0, 5.0, 20.0], -20.0)]);
    assert!(e.is_err(), "{e:?}");
}

/// `offset_an_annular_end_near_either_circular_rim`: a tube r 3.5 bored r 1.75, 200 long, its
/// far end moved out 4: the radii kept, the length 204. (The test's picks at the rims are the
/// app's face pick, not ported.)
#[test]
fn offset_an_annular_end_near_either_circular_rim() {
    let boss = cylinder([0.0; 3], [0.0, 0.0, 1.0], 3.5, 200.0);
    let bore = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 1.75, 202.0);
    let b = cut(&boss, &bore);
    let r = offset_at(&b, &[([2.625, 0.0, 200.0], 4.0)]).unwrap();
    let want = PI * (fmath::powi(3.5, 2) - fmath::powi(1.75, 2)) * 204.0;
    assert!(rel(vol(&r), want) < 1e-9, "{} vs {want}", vol(&r));
    sound("longer tube", &r);
}

/// `offsetting_the_outer_wall_of_a_thin_ring_moves_the_wall_and_not_the_bottom`: a ring of
/// radii 50 and 25, `h` high, its outer wall out 0.45 (and then its bore in 0.45 too).
#[test]
fn offsetting_the_outer_wall_of_a_thin_ring_moves_the_wall_and_not_the_bottom() {
    let d = 0.45;
    for h in [0.1, 0.2, 1.0] {
        let ring = extrude_in(
            &at([0.0; 3]),
            circle([0.0, 0.0], 50.0),
            vec![circle([0.0, 0.0], 25.0)],
            0.0,
            h,
        );
        let (outer, bore) = ([50.0, 0.0, h / 2.0], [-25.0, 0.0, h / 2.0]);
        let r = offset_at(&ring, &[(outer, d)]).unwrap();
        let want = PI * (fmath::powi(50.0 + d, 2) - fmath::powi(25.0, 2)) * h;
        assert!(rel(vol(&r), want) < 1e-9, "h {h}: {} vs {want}", vol(&r));
        face_at(&r, [50.0 + d, 0.0, h / 2.0]);
        let r = offset_at(&ring, &[(outer, d), (bore, d)]).unwrap();
        let want = PI * (fmath::powi(50.0 + d, 2) - fmath::powi(25.0 - d, 2)) * h;
        assert!(
            rel(vol(&r), want) < 1e-9,
            "h {h}, both walls: {} vs {want}",
            vol(&r)
        );
        sound("ring", &r);
    }
}

/// `thicken_offsets_the_surface`: a 10 square patch thickened 2 along its normal is 0..2 in z,
/// half each way -1..1, and against the normal 200 too.
#[test]
fn thicken_offsets_the_surface() {
    let s = patch_in(&at([0.0; 3]), square(0.0, 0.0, 10.0, 10.0), vec![]);
    let t = thick(&s, Thicken::Out(mm(2.0))).unwrap();
    assert!((vol(&t) - 200.0).abs() < 1e-9, "{}", vol(&t));
    let (lo, hi) = span_of(&t, 2);
    assert!(lo.abs() < 1e-9 && (hi - 2.0).abs() < 1e-9, "z {lo}..{hi}");
    sound("slab", &t);
    let both = thick(
        &s,
        Thicken::Both {
            out: mm(1.0),
            inside: mm(1.0),
        },
    )
    .unwrap();
    let (lo, hi) = span_of(&both, 2);
    assert!(
        (lo + 1.0).abs() < 1e-9 && (hi - 1.0).abs() < 1e-9,
        "z {lo}..{hi}"
    );
    face_at(&both, [5.0, 5.0, 1.0]);
    face_at(&both, [5.0, 5.0, -1.0]);
    let against = thick(&s, Thicken::In(mm(2.0))).unwrap();
    assert!((vol(&against) - 200.0).abs() < 1e-9);
    let (lo, hi) = span_of(&against, 2);
    assert!((lo + 2.0).abs() < 1e-9 && hi.abs() < 1e-9, "z {lo}..{hi}");
}

/// `a_wall_with_no_room_inside_is_refused`: the L's largest inscribed ball, at its inner
/// corner, has radius 15 sqrt 2 / (1 + sqrt 2) = 8.7868; a closed shell thicker than that has no
/// cavity and is refused, as is one of 8.78, whose cavity's edge at that corner closes to
/// nothing, and an open-topped one of 8.8. (The refusals' words are the app's.)
#[test]
fn a_wall_with_no_room_inside_is_refused() {
    let b = ell();
    for t in [8.8, 9.5, 12.0, 8.78] {
        let e = shelled(&b, &[], t);
        assert!(e.is_err(), "{t}: {:?}", e.map(|r| vol(&r)));
    }
    let e = shelled(&b, &[[5.0, 5.0, 20.0]], 8.8);
    assert!(e.is_err(), "open: {:?}", e.map(|r| vol(&r)));
    // the same L shelled well inside its room builds, two shells
    let r = shelled(&b, &[], 2.0).unwrap();
    assert_eq!(solid_shells(&r), 2);
}

/// `shell_open_at_a_hole_wall_opens_the_whole_wall`: a 40 by 30 by 12.5 plate with an r 5 hole,
/// shelled 2.5 open at the hole's wall: the cavity is the plate inset by 2.5 less the hole's
/// cylinder, open to the hole.
#[test]
fn shell_open_at_a_hole_wall_opens_the_whole_wall() {
    let plate = extrude_in(
        &at([0.0; 3]),
        square(0.0, 0.0, 40.0, 30.0),
        vec![circle([20.0, 15.0], 5.0)],
        0.0,
        12.5,
    );
    let r = shelled(&plate, &[[25.0, 15.0, 6.25]], 2.5).unwrap();
    let want = (15000.0 - PI * 25.0 * 12.5) - (35.0 * 25.0 * 7.5 - PI * 25.0 * 7.5);
    assert!(rel(vol(&r), want) < 1e-9, "{} vs {want}", vol(&r));
    sound("plate open at its hole", &r);
}

/// `a_shell_whose_walls_would_meet_is_refused_saying_so`: a 40 square plate 10 thick with an
/// r 2 hole 3 from its side, shelled 1.5 open at the top: the hole's offset (r 3.5) just
/// reaches the side's, so the walls would meet along a line. Refused (the words are the
/// app's).
#[test]
fn a_shell_whose_walls_would_meet_is_refused_saying_so() {
    let plate = extrude_in(
        &at([0.0; 3]),
        square(0.0, 0.0, 40.0, 40.0),
        vec![circle([5.0, 20.0], 2.0)],
        0.0,
        10.0,
    );
    let e: Result<_, OffsetError> = shelled(&plate, &[[35.0, 20.0, 10.0]], 1.5);
    assert!(e.is_err(), "{:?}", e.map(|r| vol(&r)));
}
