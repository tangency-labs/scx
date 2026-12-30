// Written for solidcorex. Apache-2.0.
//! A hole whose corner is exactly the resolution from a side of the outer loop is apart from it, and
//! one nearer by the last digit touches it (row `PF11531`). Every place, every gap and the resolution
//! are exact in binary, so each answer is known by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{PlanarError, Region, Segment, bounds_region};

/// `2^-n`.
fn part(n: u32) -> f64 {
    1.0 / f64::from(1_u32 << n)
}

fn ring(corners: [[f64; 2]; 4]) -> Vec<Segment> {
    let [a, b, c, d] = corners.map(|[x, y]| Point2::new(x, y));
    vec![
        Segment::line(a, b),
        Segment::line(b, c),
        Segment::line(c, d),
        Segment::line(d, a),
    ]
}

const SQUARE: [[f64; 2]; 4] = [[0.0, 0.0], [32.0, 0.0], [32.0, 32.0], [0.0, 32.0]];

/// Whether the loops bound a region at `zone`, for [`Region::new`] and for [`bounds_region`]; a
/// refusal is a touch.
fn held(outer: [[f64; 2]; 4], holes: &[[[f64; 2]; 4]], zone: f64) -> [bool; 2] {
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let holes: Vec<_> = holes.iter().map(|h| ring(*h)).collect();
    let told = |r: Result<(), PlanarError>| match r {
        Ok(()) => true,
        Err(PlanarError::Touching { .. }) => false,
        Err(e) => panic!("{e:?}"),
    };
    let whole = Region::new(ring(outer), holes.clone(), res).map(|_| ());
    [
        told(whole),
        told(bounds_region(
            ring(outer),
            holes,
            res,
            |_| Ok(()),
            |_, _| Ok(res.zone()),
        )),
    ]
}

/// The gap `m` steps of `2^-19` of the resolution over it, at one corner of the hole or at two.
#[test]
fn a_corner_exactly_the_resolution_off_a_side_stays_and_a_nearer_one_touches() {
    let zone = part(16);
    for m in -4..=1_i32 {
        let g = zone * (1.0 + f64::from(m) * part(19));
        let hole = |last: f64| [[8.0, g], [8.0, 16.0], [16.0, 16.0], [16.0, last]];
        assert_eq!(held(SQUARE, &[hole(4.0)], zone), [m > 0, m >= 0], "{m}");
        assert_eq!(held(SQUARE, &[hole(g)], zone), [m > 0; 2], "level {m}");
    }
}

/// The same beside a leaning side, whose length is no power of two, near the origin and far off, where
/// one step of a coordinate is a thousandth of the gap.
#[test]
fn a_leaning_side_is_measured_square_to_it() {
    let (zone, step) = (5.0 * part(18), part(28));
    for far in [0.0, f64::from(1 << 24)] {
        let at = |[x, y]: [f64; 2]| [far + x, far + y];
        // The side runs along (3, 4), and (-4, 3) / 5 is square to it.
        let outer = [[0.0, 0.0], [24.0, 32.0], [-32.0, 32.0], [-32.0, 0.0]].map(at);
        for m in -2..=2_i32 {
            let x = 12.0 - 4.0 * part(18) - f64::from(m) * step;
            let corner = [x, 16.0 + 3.0 * part(18)];
            let hole = [corner, [0.0, 17.0], [-8.0, 17.0], [-8.0, 16.0]].map(at);
            let [_, apart] = held(outer, &[hole], zone);
            assert_eq!(apart, m >= 0, "{far} {m}");
        }
    }
}

/// Only one corner beside one side may be so near: a second contact is judged as before, whichever is
/// met first.
#[test]
fn a_second_contact_is_no_exception() {
    let zone = part(16);
    let low = [[4.0, zone], [2.0, 8.0], [4.0, 9.0], [6.0, 8.0]];
    let beside = |x: f64| low.map(|[a, b]| [a + x, b]);
    assert_eq!(held(SQUARE, &[low], zone), [false, true]);
    assert_eq!(held(SQUARE, &[low, beside(20.0)], zone), [false; 2]);
    assert_eq!(held(SQUARE, &[beside(20.0), low], zone), [false; 2]);
    // One corner of a hole beside two sides of the outer loop.
    let tucked = [[zone, zone], [8.0, 4.0], [8.0, 8.0], [4.0, 8.0]];
    assert_eq!(held(SQUARE, &[tucked], zone), [false; 2]);
    // A corner beside another hole's side.
    let shelf = [
        [1.0, 10.0],
        [1.0, 9.0 + zone],
        [30.0, 9.0 + zone],
        [30.0, 10.0],
    ];
    assert_eq!(held(SQUARE, &[beside(1.0), shelf], zone), [false; 2]);
    let clear = low.map(|[a, b]| [a, b + 1.0 - zone]);
    let shelf = [[1.0, 11.0], [1.0, 10.0], [30.0, 10.0], [30.0, 11.0]];
    assert_eq!(held(SQUARE, &[clear, shelf], zone), [false, true]);
}

/// Where the caller knows how its places were rounded, a gap short by no more than that is the resolution,
/// and one short by more touches as before. The least gap is asked for square to the side.
#[test]
fn a_gap_short_by_what_the_caller_knows_of_rounding_stays() {
    let zone = part(16);
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    for (short, off, stays) in [(1, 1, true), (2, 1, false), (0, 0, true), (1, 0, false)] {
        let less = |k: i32| zone * (1.0 - f64::from(k) * part(30));
        let hole = [[8.0, less(short)], [8.0, 16.0], [16.0, 16.0], [16.0, 4.0]];
        let read: Result<(), PlanarError> = bounds_region(
            ring(SQUARE),
            vec![ring(hole)],
            res,
            |_| Ok(()),
            |n, _| {
                assert_eq!(n.x, 0.0);
                Ok(Length::from_mm(less(off)))
            },
        );
        assert_eq!(read.is_ok(), stays, "{short} {off}: {read:?}");
    }
}

/// Every step is paid for before it is taken: a grant of the whole is enough and any smaller one is the
/// answer, for a square whose hole stands clear, touches or holds by the resolution alone.
#[test]
fn a_region_that_holds_by_the_resolution_is_paid_for() {
    #[derive(Debug, PartialEq)]
    enum End {
        Loops(PlanarError),
        Spent,
    }
    impl From<PlanarError> for End {
        fn from(e: PlanarError) -> Self {
            Self::Loops(e)
        }
    }
    let zone = part(16);
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    for gap in [4.0, zone, 0.5 * zone] {
        let hole = [[8.0, gap], [8.0, 16.0], [16.0, 16.0], [16.0, 5.0]];
        let read = |grant: u64| {
            let mut left = grant;
            let pay = |units: u64| match left.checked_sub(units) {
                Some(rest) => {
                    left = rest;
                    Ok(())
                }
                None => Err(End::Spent),
            };
            let r = bounds_region(ring(SQUARE), vec![ring(hole)], res, pay, |_, _| {
                Ok(res.zone())
            });
            (r, grant - left)
        };
        let (whole, all) = read(u64::MAX);
        assert_eq!(whole.is_ok(), gap >= zone, "{whole:?}");
        assert!(all > 0);
        assert_eq!(read(all).0, whole);
        for grant in 0..all {
            assert_eq!(read(grant).0, Err(End::Spent), "{gap} {grant}");
        }
    }
}
