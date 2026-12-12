// Written for solidcorex. Apache-2.0.
//! SolidCraft's `kernel-solidcore/tests/shell_barrel.rs` (batch B12): shelling a barrel whose
//! side is a circular meridian keeps the curved wall through the rim. (Its STEP round trip is
//! the interchange crates' and is not ported here.)

use core::f64::consts::PI;
use scx_num::fmath;

use scx_brep::Brep;
use scx_make::Turn;
use scx_planar::{Region, Segment, Sense};

use super::{frame, inside, near, p2, shelled, solid_shells, sound, vol, with_cx};

const RADIUS: f64 = 24.0;
const CENTRE: f64 = -10.0;
const HALF_HEIGHT: f64 = 13.4;

/// The barrel: the meridian arc of radius 24 about (-10, 13.4) between z = 0 and 26.8, closed
/// by the axis and two flat caps, turned round z.
fn barrel() -> Brep {
    let angle = fmath::asin(HALF_HEIGHT / RADIUS);
    let end = CENTRE + RADIUS * fmath::cos(angle);
    let top = 2.0 * HALF_HEIGHT;
    let segs = vec![
        Segment::line(p2(0.0, 0.0), p2(end, 0.0)),
        Segment::arc(
            p2(CENTRE, HALF_HEIGHT),
            p2(end, 0.0),
            p2(end, top),
            Sense::Forward,
        ),
        Segment::line(p2(end, top), p2(0.0, top)),
        Segment::line(p2(0.0, top), p2(0.0, 0.0)),
    ];
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| {
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        scx_make::revolve(&region, &f, Turn::Full, cx).unwrap().body
    })
}

/// The integral of `pi (CENTRE + sqrt(r^2 - (z - HALF_HEIGHT)^2))^2 dz`.
fn integral(r: f64, z: f64) -> f64 {
    let u = z - HALF_HEIGHT;
    PI * ((CENTRE * CENTRE + r * r) * u - fmath::powi(u, 3) / 3.0
        + CENTRE * (u * (r * r - u * u).sqrt() + r * r * fmath::asin(u / r)))
}

/// The barrel less the cavity of the meridian moved in by 2 (radius 22) between `lo` and `hi`.
fn check_volume(body: &Brep, lo: f64, hi: f64) {
    let want = integral(RADIUS, 2.0 * HALF_HEIGHT)
        - integral(RADIUS, 0.0)
        - (integral(RADIUS - 2.0, hi) - integral(RADIUS - 2.0, lo));
    // the cavity's wall is a fitted surface (sampled, within 3e-7 here)
    near("barrel shell", vol(body), want, 1e-6);
}

/// `shell_of_a_revolved_barrel`: two flat caps and the curved side; the closed-form barrel,
/// 14 round at mid height. Shelled 2 open at the top: one shell, a closed floor, an open cavity,
/// the wall from radius 12 to 14 at mid height and reaching the rim curved.
#[test]
fn shell_of_a_revolved_barrel() {
    let b = barrel();
    assert_eq!(b.faces().len(), 3);
    let planes = b
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Plane(_)))
        .count();
    assert_eq!(planes, 2, "two caps and the curved side");
    near(
        "barrel",
        vol(&b),
        integral(RADIUS, 2.0 * HALF_HEIGHT) - integral(RADIUS, 0.0),
        1e-9,
    );
    for turn in [0.0f64, 1.0, 2.5, 4.0] {
        let (c, s) = (fmath::cos(turn), fmath::sin(turn));
        assert!(inside(&b, [13.8 * c, 13.8 * s, HALF_HEIGHT]));
        assert!(!inside(&b, [14.2 * c, 14.2 * s, HALF_HEIGHT]));
    }
    let r = shelled(&b, &[[0.0, 0.0, 2.0 * HALF_HEIGHT]], 2.0).unwrap();
    sound("barrel shell", &r);
    assert_eq!(solid_shells(&r), 1);
    assert!(inside(&r, [0.0, 0.0, 1.0]), "closed floor");
    assert!(!inside(&r, [0.0, 0.0, 3.0]), "open cavity");
    assert!(inside(&r, [13.0, 0.0, HALF_HEIGHT]), "barrel wall");
    assert!(!inside(&r, [11.0, 0.0, HALF_HEIGHT]), "inside wall");
    assert!(
        inside(&r, [8.0, 0.0, 26.7]),
        "the curved wall reaches the rim"
    );
    check_volume(&r, 2.0, 2.0 * HALF_HEIGHT);
}

/// `barrel_shell_opens_either_or_both_caps_and_refuses_a_vanished_cavity`: open at the bottom,
/// or at both caps; walls of 11 and 24 leave no cavity, refused.
#[test]
fn barrel_shell_opens_either_or_both_caps_and_refuses_a_vanished_cavity() {
    let b = barrel();
    for both in [false, true] {
        let mut opened = vec![[0.0; 3]];
        if both {
            opened.push([0.0, 0.0, 2.0 * HALF_HEIGHT]);
        }
        let r = shelled(&b, &opened, 2.0).unwrap();
        sound("open barrel", &r);
        assert!(!inside(&r, [0.0, 0.0, 1.0]));
        assert_eq!(inside(&r, [0.0, 0.0, 25.8]), !both);
        check_volume(&r, 0.0, 2.0 * HALF_HEIGHT - if both { 0.0 } else { 2.0 });
    }
    for t in [11.0, 24.0] {
        assert!(shelled(&b, &[[0.0; 3]], t).is_err(), "{t}");
    }
}
