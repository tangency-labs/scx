// Written for solidcorex. Apache-2.0.
//! [`Implicit::planar_paid`]: what a net is read for is asked for before it is read, and a refusal ends the read.

use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

use super::super::implicit::Implicit;

/// A sheet of degree one each way over `n` spans by one: `(i, 0, 0)` and `(i, 1, 0)`, the last row lifted by `lift`.
fn grid(n: u32, lift: f64) -> Surface {
    let at = f64::from;
    let knots = [0.0].into_iter().chain((0..=n).map(at)).chain([at(n)]);
    let ku = KnotVector::new(1, knots.collect()).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let up = |i: u32| if i == n { lift } else { 0.0 };
    let points = (0..=n).flat_map(|i| [[at(i), 0.0, up(i)], [at(i), 1.0, up(i)]]);
    let net = Net::new(n as usize + 1, 2, points.collect()).unwrap();
    Surface::from(NurbsSurface::new(ku, kv, net, None).unwrap())
}

/// Whether `s` is read as a plane, what was paid for that and in how many payments; the payment after the first
/// `some` refused.
fn read(s: &Surface, some: usize) -> (Result<bool, ()>, u64, usize) {
    let Surface::Nurbs(net) = s else {
        panic!("a net")
    };
    let (mut paid, mut asked) = (0, 0);
    let got = Implicit::planar_paid(s, &net.domain(), &mut |units| {
        asked += 1;
        if asked > some {
            return Err(());
        }
        paid += units;
        Ok(())
    });
    (got.map(|x| x.is_some()), paid, asked)
}

/// Four times as many points cost four times as much, a sheet that is no plane among them, and the free read says
/// the same.
#[test]
fn a_long_net_is_paid_for_by_its_points() {
    for lift in [0.0, 1.0] {
        let [few, many] = [1024, 4096].map(|n| {
            let s = grid(n, lift);
            let (flat, paid, asked) = read(&s, usize::MAX);
            assert_eq!(flat, Ok(lift == 0.0), "{n} {lift}");
            let Surface::Nurbs(net) = &s else { panic!() };
            assert_eq!(Implicit::planar(&s, &net.domain()).is_some(), lift == 0.0);
            let points = 2 * (u64::from(n) + 1);
            // the copy, the finite points, their middle, the two farthest and how far each is off
            assert!(paid >= 6 * points, "{n} {lift}: {paid}");
            assert!(asked as u64 > 5 * points / 256, "{n} {lift}: {asked}");
            paid
        });
        assert!((3 * few..=4 * few).contains(&many), "{few} {many}");
    }
}

/// A payment refused, the first or any later one, ends the read at once.
#[test]
fn a_refused_payment_ends_the_read_at_once() {
    for (n, lift) in [(3, 0.0), (3, 1.0), (1024, 0.0)] {
        let s = grid(n, lift);
        let (_, _, all) = read(&s, usize::MAX);
        let (first, paid, asked) = read(&s, 0);
        assert_eq!((first, paid, asked), (Err(()), 0, 1));
        for some in [1, 2, all / 3, all / 2, all - 1] {
            let (got, _, asked) = read(&s, some);
            assert_eq!((got, asked), (Err(()), some + 1), "{n} {lift} {some}");
        }
        assert!(read(&s, all).0.is_ok());
    }
    // a surface with no net is not read
    let plane = scx_surface::Plane::new(scx_num::frame::Frame::WORLD);
    let whole = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let got = Implicit::planar_paid(&Surface::Plane(plane), &whole, &mut |_| Err(()));
    assert!(matches!(got, Ok(None)));
}
