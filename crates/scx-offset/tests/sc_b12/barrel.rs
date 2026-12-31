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
    // 24 leaves no room; 11 and 12 seal a cavity off the floor
    // (`walls_of_11_and_12_seal_the_lemon_cavity_off_the_open_floor`)
    assert!(shelled(&b, &[[0.0; 3]], 24.0).is_err());
}

/// SolidCraft's hint for the refused wall of 24 tries half of it (sc-calls
/// `shell-3da9c6cda540`, row PF4466): a wall of 12 open at the bottom. The meridian moved in by
/// 12 (radius 12 about (-10, 13.4)) crosses the axis just inside both of its ends, so the
/// cavity is the lemon between the two crossings, `z = 13.4 -+ sqrt(44)`, capped by the top
/// moved down to 14.8: sealed off from the open floor, a void inside the barrel. The pin builds
/// it (5 faces, 5 edges, 4 vertices; volume 13610.976066038207); the closed form is the barrel
/// less the lemon below 14.8. The floor is covered, so here it keeps its own wall (row PF11994): the lemon is cut at 12
/// too, as with nothing picked. A wall of 11 is the same shape, the lemon of radius 13 from
/// `13.4 - sqrt(69)` up to 15.8: the side is 7.28 from the axis at the floor, so the cavity
/// does not reach it. The pin refuses 11 (`LoopGapUncertified`, its loop check, not the shape;
/// SolidCraft's test took that refusal as a vanished cavity): scx builds it.
#[test]
fn walls_of_11_and_12_seal_the_lemon_cavity_off_the_open_floor() {
    let b = barrel();
    for t in [12.0_f64, 11.0] {
        let r = shelled(&b, &[[0.0; 3]], t).unwrap();
        sound("barrel shell", &r);
        // the outer skin and the void's
        assert_eq!(solid_shells(&r), 2, "{t}");
        let inner = RADIUS - t;
        // the lemon's lower tip is under the floor's own wall
        let low = t.max(HALF_HEIGHT - (inner * inner - CENTRE * CENTRE).sqrt());
        let top = 2.0 * HALF_HEIGHT - t;
        let want = integral(RADIUS, 2.0 * HALF_HEIGHT)
            - integral(RADIUS, 0.0)
            - (integral(inner, top) - integral(inner, low));
        near("barrel shell", vol(&r), want, 1e-6);
        // the void's radius at mid height
        let mid = CENTRE + inner;
        assert!(inside(&r, [0.0, 0.0, 1.0]), "{t}: the floor stays");
        assert!(
            inside(&r, [0.0, 0.0, low - 0.5]),
            "{t}: solid below the cavity"
        );
        assert!(!inside(&r, [0.0, 0.0, HALF_HEIGHT]), "{t}: the void");
        assert!(
            !inside(&r, [mid - 0.5, 0.0, HALF_HEIGHT]),
            "{t}: the void at mid height"
        );
        assert!(inside(&r, [mid + 0.5, 0.0, HALF_HEIGHT]), "{t}: the wall");
        assert!(
            inside(&r, [0.0, 0.0, top + 0.7]),
            "{t}: solid above the cavity's top"
        );
    }
}

/// The same walls with nothing open, and 11.9 just below the 11.9462 from which the side's offset
/// passes the axis at the rims (row PF12326): the hollow lies between the moved caps, clear of the
/// axis at 11 and 12 alike.
#[test]
fn walls_of_11_and_12_with_nothing_open_leave_no_crossing_on_the_cavity() {
    let b = barrel();
    let whole = integral(RADIUS, 2.0 * HALF_HEIGHT) - integral(RADIUS, 0.0);
    for (t, known) in [
        (11.0, Some(13_544.538_586)),
        (11.9, None),
        (12.0, Some(13_639.451_390)),
    ] {
        let r = shelled(&b, &[], t).unwrap();
        sound("closed barrel", &r);
        assert_eq!((r.faces().len(), solid_shells(&r)), (6, 2), "{t}");
        let inner = RADIUS - t;
        let want = whole - (integral(inner, 2.0 * HALF_HEIGHT - t) - integral(inner, t));
        assert!(
            known.is_none_or(|k: f64| (k - want).abs() < 1e-5),
            "{t}: {want}"
        );
        near("closed barrel", vol(&r), want, 1e-9);
    }
}
