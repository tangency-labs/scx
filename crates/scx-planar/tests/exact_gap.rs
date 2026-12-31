// Written for solidcorex. Apache-2.0.
//! A hole whose corner is exactly the resolution from a side of the outer loop is apart from it, and
//! one nearer by the last digit touches it (row `PF11531`). Every place, every gap and the resolution
//! are exact in binary, so each answer is known by hand.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::convert::Infallible;

use scx_num::frame::{Frame, Sense};
use scx_num::tol::rounding_along;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment, loops_hold};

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

/// What [`loops_hold`] says of the loops in the plane z = 0 of a body whose places reach `at`.
fn read(loops: Vec<Vec<Segment>>, res: Resolution, at: [f64; 3]) -> Result<usize, PlanarError> {
    read_in(&Frame::WORLD, loops, res, at)
}

/// [`read`] in the plane of `frame`.
fn read_in(
    frame: &Frame,
    loops: Vec<Vec<Segment>>,
    res: Resolution,
    at: [f64; 3],
) -> Result<usize, PlanarError> {
    let places = |_: &mut dyn FnMut(u64) -> Result<(), Infallible>| Ok(at);
    match loops_hold(loops, res, frame, places, |_| Ok(())) {
        Ok(told) => told,
        Err(never) => match never {},
    }
}

/// Whether the loops bound a region at `zone`, for [`Region::new`] and for [`loops_hold`], which knows no
/// more of the body than they say; a refusal is a touch.
fn held(outer: [[f64; 2]; 4], holes: &[[[f64; 2]; 4]], zone: f64) -> [bool; 2] {
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let holes: Vec<_> = holes.iter().map(|h| ring(*h)).collect();
    let told = |r: Result<(), PlanarError>| match r {
        Ok(()) => true,
        Err(PlanarError::Touching { .. }) => false,
        Err(e) => panic!("{e:?}"),
    };
    let whole = Region::new(ring(outer), holes.clone(), res).map(|_| ());
    let loops = core::iter::once(ring(outer)).chain(holes).collect();
    [told(whole), told(read(loops, res, [0.0; 3]).map(drop))]
}

/// The gap `m` steps of `2^-19` of the resolution over it, at one corner of the hole or at two.
#[test]
fn a_corner_exactly_the_resolution_off_a_side_stays_and_a_nearer_one_touches() {
    let zone = part(16);
    for m in -4..=1_i32 {
        let g = zone * (1.0 + f64::from(m) * part(19));
        let hole = |last: f64| [[8.0, g], [8.0, 16.0], [16.0, 16.0], [16.0, last]];
        assert_eq!(held(SQUARE, &[hole(4.0)], zone), [m >= 0; 2], "{m}");
        assert_eq!(held(SQUARE, &[hole(g)], zone), [m >= 0; 2], "level {m}");
    }
}

/// The same beside a leaning side, whose length is no power of two, near the origin and far off, where
/// one step of a coordinate is a thousandth of the gap: there the numbers themselves tell the gap no better
/// than by some twenty such steps ([`rounding_along`]).
#[test]
fn a_leaning_side_is_measured_square_to_it() {
    let (zone, step) = (5.0 * part(18), part(28));
    for far in [0.0, f64::from(1 << 24)] {
        let at = |[x, y]: [f64; 2]| [far + x, far + y];
        // The side runs along (3, 4), and (-4, 3) / 5 is square to it.
        let outer = [[0.0, 0.0], [24.0, 32.0], [-32.0, 32.0], [-32.0, 0.0]].map(at);
        let known = rounding_along(Vec3::new(-0.8, 0.6, 0.0), [far + 32.0; 3]).mm();
        for m in [-90, -70, -2, -1, 0, 1, 2_i32] {
            let x = 12.0 - 4.0 * part(18) - f64::from(m) * step;
            let corner = [x, 16.0 + 3.0 * part(18)];
            let hole = [corner, [0.0, 17.0], [-8.0, 17.0], [-8.0, 16.0]].map(at);
            // a step along x is four fifths of one across the side
            let short = f64::from(-m) * step * 0.8;
            assert!(short <= 0.0 || !(0.5..2.0).contains(&(short / known)));
            assert_eq!(held(outer, &[hole], zone), [short < known; 2], "{far} {m}");
        }
    }
}

/// However many places are exactly the resolution apart, and wherever they are, each stays (D190); with one of
/// them nearer by a 2^19th of it, all is refused.
#[test]
fn every_gap_of_the_resolution_stays_and_one_nearer_is_found_among_them() {
    let zone = part(16);
    for (z, stays) in [(zone, true), (zone * (1.0 - part(19)), false)] {
        let held = |holes: &[[[f64; 2]; 4]]| {
            let told = held(SQUARE, holes, zone);
            assert_eq!(told, [stays; 2], "{holes:?} {z:e}");
        };
        let low = |z: f64| [[4.0, z], [2.0, 8.0], [4.0, 9.0], [6.0, 8.0]];
        let beside = |x: f64, z: f64| low(z).map(|[a, b]| [a + x, b]);
        held(&[low(z)]);
        held(&[low(z), beside(20.0, zone)]);
        held(&[beside(20.0, zone), low(z)]);
        // One corner of a hole beside two sides of the outer loop.
        held(&[[[z, zone], [8.0, 4.0], [8.0, 8.0], [4.0, 8.0]]]);
        // A corner beside another hole's side.
        let shelf = [[1.0, 10.0], [1.0, 9.0 + z], [30.0, 9.0 + z], [30.0, 10.0]];
        held(&[beside(1.0, zone), shelf]);
        let clear = low(zone).map(|[a, b]| [a, b + 1.0 - z]);
        let shelf = [[1.0, 11.0], [1.0, 10.0], [30.0, 10.0], [30.0, 11.0]];
        held(&[clear, shelf]);
    }
}

/// Where the body's places reach farther out than the loops, a gap short by no more than their rounding is the
/// resolution, and one short by more touches. How far they reach along the side lends it nothing, and where their
/// rounding is no small part of the resolution the loops' own places tell.
#[test]
fn a_gap_short_by_the_rounding_of_the_bodys_places_stays() {
    let zone = part(16);
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    let far = f64::from(1 << 20);
    let known = rounding_along(Vec3::Y, [0.0, far, 0.0]).mm();
    assert!(known < zone / 1000.0);
    let hole = |short: f64| {
        let low = zone - short;
        ring([[8.0, low], [8.0, 16.0], [16.0, 16.0], [16.0, 4.0]])
    };
    let read = |short: f64, at: [f64; 3]| read(vec![ring(SQUARE), hole(short)], res, at).is_ok();
    for (short, out, stays) in [
        (0.9 * known, far, true),
        (1.1 * known, far, false),
        (0.9 * known, 0.0, false),
        (0.0, 0.0, true),
    ] {
        assert_eq!(read(short, [0.0, out, 0.0]), stays, "{short:e} {out}");
    }
    assert!(!read(0.9 * known, [far, 0.0, far]));
    let past = f64::from(1 << 30);
    assert!(read(0.0, [0.0, past, 0.0]) && !read(0.01 * zone, [0.0, past, 0.0]));
}

/// A gap of `k 2^-28` under a hole, in a plane whose origin lies `o` off along y: every coordinate is exact about
/// both origins. At 2660 it is 9.0e-8 short of the resolution, which the rounding of coordinates that reach 32 does
/// not explain, and that of an origin 2^24 off added to them would, as at 2670 that of the coordinates about it. How far the origin lies changes nothing: not in
/// [`loops_hold`], nor in a region asked whether it stands in the plane, nor in one held to how far out its body is.
#[test]
fn how_far_the_planes_origin_lies_excuses_no_gap() {
    let zone = 1e-5;
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    for o in [0.0, f64::from(1 << 24)] {
        let frame = Frame::new(Point3::new(0.0, o, 0.0), Vec3::Z, Vec3::X).unwrap();
        for (k, stays) in [(2600, false), (2660, false), (2670, false), (2685, true)] {
            let g = f64::from(k) * part(28);
            assert_eq!((g - o) + o, g);
            let from = |corners: [[f64; 2]; 4]| ring(corners.map(|[x, y]| [x, y - o]));
            let hole = || from([[8.0, g], [8.0, 16.0], [16.0, 16.0], [16.0, g]]);
            for at in [[32.0, 32.0, 0.0], [0.0; 3]] {
                let told = read_in(&frame, vec![from(SQUARE), hole()], res, at);
                if stays {
                    assert_eq!(told, Ok(0), "{o} {k}");
                } else {
                    let touches = matches!(told, Err(PlanarError::Touching { .. }));
                    assert!(touches, "{o} {k}: {told:?}");
                }
            }
            // The outline's own coordinates are all that a region knows, until it is told of the plane.
            let own = Region::new(from(SQUARE), vec![hole()], res);
            assert_eq!(own.is_ok(), stays || (k == 2670 && o > 0.0), "{o} {k}");
            if let Ok(own) = own {
                assert_eq!(own.stands_in(&[frame], 0.0).is_ok(), stays, "{o} {k}");
                assert_eq!(own.stands_within(32.0).is_ok(), stays, "{o} {k}");
            }
        }
    }
}

/// A side exactly the resolution long and an arc of just that radius are one of a body too, and a shorter one
/// is none; what holds so is counted.
#[test]
fn a_side_and_a_radius_of_the_resolution_stay() {
    let zone = part(16);
    let res = Resolution::new(Length::from_mm(zone)).unwrap();
    for m in -1..=1_i32 {
        let z = zone * (1.0 + f64::from(m) * part(19));
        let short = ring([[0.0, 0.0], [32.0, 0.0], [32.0, 32.0], [0.0, z]]);
        let told = read(vec![short], res, [0.0; 3]);
        // the side itself, and what stands at its two ends
        assert_eq!(
            told.ok().map(|n| n > 0),
            (m >= 0).then_some(m == 0),
            "side {m}"
        );
        let p = Point2::new;
        let round = vec![
            Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
            Segment::line(p(4.0, 0.0), p(4.0, 4.0)),
            Segment::line(p(4.0, 4.0), p(-z, 4.0)),
            Segment::line(p(-z, 4.0), p(-z, z)),
            Segment::arc(p(0.0, z), p(-z, z), p(0.0, 0.0), Sense::Forward),
        ];
        let told = read(vec![round], res, [0.0; 3]);
        assert_eq!(told.is_ok(), m >= 0, "arc {m}: {told:?}");
    }
}

/// Every step is paid for before it is taken: a grant of the whole is enough and any smaller one is the
/// answer, for a square whose hole stands clear, touches or holds by the resolution alone.
#[test]
fn a_region_that_holds_by_the_resolution_is_paid_for() {
    #[derive(Debug, PartialEq)]
    struct Spent;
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
                None => Err(Spent),
            };
            // a walk of 5 units for the places
            let places = |pay: &mut dyn FnMut(u64) -> Result<(), Spent>| pay(5).map(|()| [0.0; 3]);
            let loops = vec![ring(SQUARE), ring(hole)];
            let r = loops_hold(loops, res, &Frame::WORLD, places, pay);
            (r, grant - left)
        };
        let (whole, all) = read(u64::MAX);
        let told = whole.as_ref().unwrap();
        assert_eq!(told.is_ok(), gap >= zone, "{told:?}");
        assert_eq!(told.as_ref().is_ok_and(|&n| n > 0), gap == zone);
        assert!(all > 0);
        assert_eq!(read(all).0, whole);
        for grant in 0..all {
            assert_eq!(read(grant).0, Err(Spent), "{gap} {grant}");
        }
    }
}
