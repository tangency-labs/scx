// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use super::*;

/// A circle of radius 20 in the plane `z = 0`, its centre `out` along `x`, and the line along `x` at
/// `y`, 8 over that plane: it stands off by 8 at the least while it crosses over the circle.
fn over(y: f64, out: f64) -> Apart {
    let centre = Point3::new(out, 0.0, 0.0);
    let near = [FRAC_PI_2, -FRAC_PI_2];
    Apart::new(
        (centre, [Vec3::X, Vec3::Y], 20.0),
        (Point3::new(-3.0, y, 8.0), Vec3::X),
        &near,
    )
    .unwrap()
}

/// The angles in `[0, 2 pi)`, ascending.
fn angles(a: &Apart) -> Vec<f64> {
    let mut out: Vec<f64> = (a.least().unwrap().iter())
        .map(|l| l.angle.rem_euclid(TAU))
        .collect();
    out.sort_by(f64::total_cmp);
    out
}

#[test]
fn the_least_distance_is_told_to_the_last_bit() {
    let under = 8.0 - 8f64.next_down();
    for out in [0.0, 1e6, 4_294_967_296.0] {
        for y in [20.0, 19.999_999, 12.0, 0.0] {
            let a = over(y, out);
            assert!(a.all_beyond(&[5.0, 3.0]).unwrap(), "{out} {y}");
            assert!(a.all_beyond(&[5.0, 3.0, -under]).unwrap(), "{out} {y}");
            assert!(!a.all_beyond(&[5.0, 3.0, under]).unwrap(), "{out} {y}");
            assert!(!a.all_beyond(&[5.0, 3.0, 1e-30]).unwrap(), "{out} {y}");
        }
        // A bit past the circle it stands off more: by `1e-14` squared over 16.
        let past = over(20.0 + 1e-14, out);
        assert!(past.all_beyond(&[8.0, 1e-32]).unwrap(), "{out}");
        assert!(!past.all_beyond(&[8.0, 1e-28]).unwrap(), "{out}");
    }
}

#[test]
fn least_places_are_counted_however_near_they_are() {
    for down in [1e-2, 1e-6, 1e-10, 1e-14] {
        let y = 20.0 - down;
        let half = fmath::acos(y / 20.0);
        // The arc's cosine is no sharper than its argument.
        let sharp = f64::EPSILON / half;
        let got = angles(&over(y, 0.0));
        assert_eq!(got.len(), 2, "{down}");
        for (u, want) in got.iter().zip([FRAC_PI_2 - half, FRAC_PI_2 + half]) {
            assert!(
                (u - want).abs() <= 1e-15 + 4.0 * sharp,
                "{down}: {u} {want}"
            );
        }
    }
    for y in [20.0, 20.0 + 1e-14, 21.0] {
        assert_eq!(angles(&over(y, 0.0)), [FRAC_PI_2], "{y}");
        assert_eq!(angles(&over(-y, 0.0)), [1.5 * PI], "{y}");
    }
}

/// A line that leans over the whole circle: against distances asked all round.
#[test]
fn a_leaning_line_is_least_where_the_distances_are() {
    let (on, d) = (Point3::new(1.5, -4.0, 9.0), Vec3::new(0.75, 0.5, 0.125));
    let centre = Point3::new(0.5, 0.25, -1.0);
    let a = Apart::new((centre, [Vec3::Z, Vec3::X], 7.0), (on, d), &[]).unwrap();
    let off = |u: f64| {
        let (sn, cs) = fmath::sin_cos(u);
        let q = centre + Vec3::Z * (7.0 * cs) + Vec3::X * (7.0 * sn);
        (on - q).cross(d).length() / d.length()
    };
    let n = 200_000;
    let step = TAU / f64::from(n);
    let mut want = Vec::new();
    for i in 0..n {
        let u = f64::from(i) * step;
        if off(u) < off(u - step) && off(u) <= off(u + step) {
            want.push(u);
        }
    }
    let got = angles(&a);
    assert_eq!(got.len(), want.len(), "{got:?} {want:?}");
    assert!((got.iter().zip(&want)).all(|(g, w)| (g - w).abs() <= step));
    let least = got.iter().map(|u| off(*u)).fold(f64::INFINITY, f64::min);
    assert!(a.all_beyond(&[least, -1e-12]).unwrap());
    assert!(!a.all_beyond(&[least, 1e-12]).unwrap());
}
