// Written for solidcorex. Apache-2.0.
//! The joints of an offset are paid for one by one, before each is read.
#![allow(clippy::unwrap_used)]

use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use super::{Corner, Draft, build};
use crate::{Region, Segment};

fn polygon(n: u32) -> Region {
    let at = |i: u32| {
        let t = f64::from(i % n) / f64::from(n) * core::f64::consts::TAU;
        Point2::new(10.0 * fmath::cos(t), 10.0 * fmath::sin(t))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    Region::new(sides, Vec::new(), Resolution::DEFAULT).unwrap()
}

#[test]
fn a_stop_between_two_joints_ends_there() {
    for n in [12, 48] {
        let asked = |stop_at: u32| {
            let (stop, mut asked) = (Stop::new(), 0);
            let mut pay = || {
                asked += 1;
                if asked == stop_at {
                    stop.set();
                }
                stop.check()
            };
            let draft = Draft::new(0.1).unwrap();
            let made = build(&polygon(n), draft, Corner::Extend, 1.0, &mut pay);
            (made.is_ok(), asked)
        };
        assert_eq!(asked(5), (false, 5));
        assert_eq!(asked(n), (false, n));
        assert_eq!(asked(n + 1), (true, n));
    }
}
