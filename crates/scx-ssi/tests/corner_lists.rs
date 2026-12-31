// Written for solidcorex. Apache-2.0.
//! What the touch of two walls in many parts keeps in memory (PF12295). A program of its own with one test: the peak
//! it reads is the whole process's.
#![cfg(target_os = "linux")]
#![allow(missing_docs, clippy::unwrap_used)]

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::touch_in_a_corner;
use scx_surface::{Cylinder, Surface};

/// The most memory this process has held so far, in KiB.
fn peak() -> usize {
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let line = status.lines().find_map(|l| l.strip_prefix("VmHWM:"));
    let kib = line.and_then(|l| l.split_whitespace().next());
    kib.unwrap().parse().unwrap()
}

/// The wall of `r` about `z` through `(0, y, 0)`, a quarter from the angle `from` on, in `n` parts one long each.
fn wall(n: u32, r: f64, y: f64, [z, x]: [Vec3; 2], from: f64) -> Vec<(Surface, Extent2d)> {
    let f = Frame::new(Point3::new(0.0, y, 0.0), z, x).unwrap();
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    let part = |i: u32| {
        let h = f64::from(i);
        let lo = c.from_step(Point2::new(from, h));
        let hi = c.from_step(Point2::new(from + 0.25 * TAU, h + 1.0));
        let over = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
        (Surface::Cylinder(c), over)
    };
    (0..n).map(part).collect()
}

/// Two walls of `n` parts each that touch in a corner, 1e5 out and a last place off. What is paid grows with the pairs
/// of parts, and what is kept with the parts alone. Every pair's form was kept from the first walk to the sections:
/// 196 MiB for 512 parts a side.
#[test]
fn walls_in_many_parts_keep_no_list_of_their_pairs() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let last = 1.0 / 68_719_476_736.0;
    // The answer for `n` parts a side with `grant` units to pay, and how much higher the peak is after it, in KiB.
    let ask = |n: u32, grant: usize| {
        let post = wall(n, 9.0, 1e5, [z, x], -0.25 * TAU);
        let bar = wall(n, 4.0, 1e5 - 5.0 - last, [x, y], 0.5 * TAU);
        let [a, b] = [&post, &bar].map(|w| w.iter().map(|(s, e)| (s, *e)).collect::<Vec<_>>());
        let before = peak();
        let mut left = grant;
        let pay = || {
            left = left.checked_sub(1).ok_or(())?;
            Ok(())
        };
        let touch = touch_in_a_corner([&a, &b], [Accuracy::ZERO; 2], res, pay);
        (touch.map(|t| t.is_some()), peak() - before)
    };
    // Three looks at each part, one at each pair for its node and one for its section.
    let paid = |n: usize| 6 * n + 2 * n * n;
    assert_eq!(ask(16, paid(16)).0, Ok(true));
    assert_eq!(ask(16, paid(16) - 1).0, Err(()));
    // To the end, and up to the first section alone.
    let (all, whole) = ask(128, paid(128));
    assert_eq!(all, Ok(true));
    let (stopped, long) = ask(512, 6 * 512 + 512 * 512);
    assert_eq!(stopped, Err(()));
    // Sixteen KiB a part, and what an allocator takes at a time.
    for (n, grown) in [(128, whole), (512, long)] {
        assert!(grown <= 2 * n * 16 + 1024, "{n} parts a side: {grown} KiB");
    }
}
