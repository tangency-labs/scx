// Written for solidcorex. Apache-2.0.
//! A round of radius `big` past a corner of two walls, square to its base, that is rounded
//! `small < big` between them (row `PF7558`): the volumes a ball of `small` leaves when it is rolled
//! on along the crease of the two walls' rounds.
//!
//! The ball's centre runs along a quarter ellipse and touches the two rounds at the ends of an
//! arc square to it, so its band's element of area is `small (|C'| + small psi' cos phi)`, `psi`
//! the turn of that arc's plane and `phi` the angle along the arc. The volume is the integral of
//! the band's height over it. Found the same (to 1e-8 of a volume of 23) by slicing the space the
//! balls leave in the corner, which reads no band.

use std::f64::consts::FRAC_PI_2;

use scx_num::fmath;

/// The volume between the base and the ball's band; `turn` is the walls' turn in radians.
#[must_use]
pub fn under_band(big: f64, small: f64, turn: f64) -> f64 {
    let (c, s) = (fmath::cos(turn / 2.0), fmath::sin(turn / 2.0));
    let p = big - small;
    unit(&|x| {
        let a = x * FRAC_PI_2;
        let (sin, cos) = (fmath::sin(a), fmath::cos(a));
        let half = fmath::hypot(cos, c * sin);
        let speed = p * fmath::hypot(sin, cos / c);
        let top = fmath::atan2(s * sin, half);
        let across = unit(&|y| {
            let phi = y * top;
            let down = fmath::cos(phi) * cos / half;
            let height = big - p * cos - small * down;
            height * down * small * (speed + small * c / (half * half) * fmath::cos(phi))
        });
        2.0 * FRAC_PI_2 * top * across
    })
}

/// What the round holds in the corner: between the base and the round, over the kite of the walls'
/// sharp corner, the point of the base `big` from both and its feet on them, less what lies past
/// the arc of the corner's own round. The band's volume, and the two walls' rounds past the planes
/// they meet it in.
#[must_use]
pub fn holds(big: f64, small: f64, turn: f64) -> f64 {
    let t = fmath::sin(turn / 2.0) / fmath::cos(turn / 2.0);
    under_band(big, small, turn) + big * big * (big - small) * t / 3.0
}

/// How far `at` stands off the ball nearest it, below zero inside: `at` is measured from the walls'
/// sharp corner on the base, along the corner's middle, across it, and off the base.
#[must_use]
pub fn off_ball(big: f64, small: f64, turn: f64, at: [f64; 3]) -> f64 {
    let c = fmath::cos(turn / 2.0);
    let p = big - small;
    let [along, across, up] = at;
    let near = |a: f64| {
        let level = (big - p * fmath::sin(a)) / c;
        let flat = fmath::hypot(along - level, across);
        fmath::hypot(flat, up - big + p * fmath::cos(a))
    };
    // the nearest of the ball's places, by halving about the best of 64
    let (mut a, mut step) = (0.0, FRAC_PI_2 / 64.0);
    for i in 1..=64 {
        let x = f64::from(i) * step;
        if near(x) < near(a) {
            a = x;
        }
    }
    while step > 1e-12 {
        step /= 2.0;
        for x in [a - step, a + step] {
            if (0.0..=FRAC_PI_2).contains(&x) && near(x) < near(a) {
                a = x;
            }
        }
    }
    near(a) - small
}

/// The integral of `f` over `[0, 1]`: ten equal pieces of four Gauss points.
fn unit(f: &dyn Fn(f64) -> f64) -> f64 {
    const NODES: [(f64, f64); 2] = [
        (0.339_981_043_584_856_26, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let pieces = 10;
    let h = 0.5 / f64::from(pieces);
    (0..pieces)
        .map(|i| {
            let m = f64::from(2 * i + 1) * h;
            let one = |(x, w): (f64, f64)| w * (f(m - h * x) + f(m + h * x));
            h * NODES.into_iter().map(one).sum::<f64>()
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_3, PI};

    /// Against the slices, and at the ends of the range: `small = big` the ball's own corner, and
    /// `small = 0` the two walls' rounds in their mitre.
    #[test]
    fn the_band_holds_what_the_slices_do() {
        for (big, small, turn, sliced) in [
            (0.5, 0.3, FRAC_PI_2, 0.021_639_42),
            (4.0, 2.0, FRAC_PI_2, 9.459_210_74),
            (5.0, 2.0, FRAC_PI_2, 15.141_618_56),
            (5.0, 2.0, FRAC_PI_3, 9.254_283_00),
            (5.0, 2.0, 2.0 * FRAC_PI_3, 23.713_319_21),
            (3.0, 1.0, 1.0, 1.591_317_12),
        ] {
            let got = under_band(big, small, turn);
            assert!((got - sliced).abs() < 2e-8, "{big} {small} {turn}: {got}");
        }
        // under a ball of 2, over the quarter of the circle about its foot
        let ball = holds(2.0, 2.0, FRAC_PI_2);
        assert!((ball - PI * 8.0 / 12.0).abs() < 1e-9, "{ball}");
        let mitre = holds(2.0, 0.0, FRAC_PI_2);
        assert!((mitre - 8.0 / 3.0).abs() < 1e-9, "{mitre}");
    }
}
