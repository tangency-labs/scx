// Written for solidcorex. Apache-2.0.
//! Row PF10945, Brett's D190: a wall between two loops of exactly the resolution stays, only a thinner one
//! goes. The loops are read as the solids' faces are.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::budget::{Stop, Stopped};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Region, Segment, touching_pairs};

/// The ring between two circles about (`x`, 0), the wall `t` thick at its thinnest, the hole `by` off.
fn ring(x: f64, by: f64, t: f64) -> Result<Region, PlanarError> {
    let circle = |x: f64, r: f64| Segment::Circle {
        centre: Point2::new(x, 0.0),
        radius: r,
        seam: UnitVec2::X,
        sense: Sense::Forward,
    };
    let inner = 2.0 - by - t;
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    Region::new(vec![circle(x, 2.0)], vec![vec![circle(x + by, inner)]], res)
}

#[test]
fn a_wall_of_exactly_the_resolution_stands_between_two_loops_and_a_thinner_one_does_not() {
    for x in [0.0_f64, 17.0, -250.0, 1e5, -1e5] {
        // A ring about one centre is as thick across x as along it, where nothing rounds but its radii. One whose
        // hole is off along x is thinnest there, and known to the rounding of the coordinates so far out.
        for (by, size) in [(0.0, 2.0), (0.5, x.abs() + 2.0)] {
            let rounding = scx_num::tol::rounding_of_copies(size).mm();
            for t in [0.5e-5, 0.9e-5, 0.99e-5, 1e-5 - 3.0 * rounding] {
                assert!(
                    matches!(ring(x, by, t), Err(PlanarError::Touching { .. })),
                    "{x} {by} {t:e}"
                );
            }
            for t in [1e-5 - 0.3 * rounding, 1e-5, 1.01e-5] {
                let made = ring(x, by, t).unwrap_or_else(|e| panic!("{x} {by} {t:e}: {e:?}"));
                assert_eq!(made.holes().len(), 1, "{x} {by} {t:e}");
                // By hand: the outer disc less the hole.
                let want = PI * (4.0 - (2.0 - by - t) * (2.0 - by - t));
                let off = (made.area() - want).abs();
                assert!(off < 1e-9 + 1e-15 * x * x, "{x} {by} {t:e}: {off:e}");
                // one of exactly the resolution is told by its rounding alone, for who still reads it as one place
                let past = made.told_by_rounding() == 0;
                assert_eq!(past, t > 1.005e-5, "{x} {by} {t:e}");
            }
        }
    }
}

/// The closed polygon through `p`.
fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    let at = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    (0..p.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect()
}

/// Whether the outline stands, [`touching_pairs`] saying the same.
fn stands(outer: &[Segment], hole: &[Segment]) -> bool {
    let pairs = touching_pairs(outer.to_vec(), vec![hole.to_vec()], Resolution::DEFAULT).unwrap();
    let made = Region::new(outer.to_vec(), vec![hole.to_vec()], Resolution::DEFAULT);
    match made {
        Ok(_) => assert!(pairs.is_empty(), "{pairs:?}"),
        Err(PlanarError::Touching { a, b }) => assert_eq!(pairs.first(), Some(&(a, b))),
        Err(e) => panic!("{e:?}"),
    }
    pairs.is_empty()
}

/// 2^24, 2^26.
const FAR: [f64; 2] = [16_777_216.0, 67_108_864.0];

#[test]
fn how_far_out_a_wall_runs_along_itself_allows_it_nothing() {
    for k in [0.0, FAR[0], FAR[1], -FAR[1], 1e8] {
        for h in [
            9e-6,
            9.8e-6,
            9.95e-6,
            9.999e-6,
            9.999_999e-6,
            1e-5,
            1.001e-5,
        ] {
            let outer = [[k, 0.0], [k + 10.0, 0.0], [k + 10.0, 10.0], [k, 10.0]];
            let hole = [
                [k + 2.0, h],
                [k + 2.0, h + 4.0],
                [k + 7.0, h + 4.0],
                [k + 7.0, h],
            ];
            let swap = |p: &[[f64; 2]; 4]| p.map(|[x, y]| [y, x]);
            for (o, i) in [(outer, hole), (swap(&outer), swap(&hole))] {
                assert_eq!(
                    stands(&polygon(&o), &polygon(&i)),
                    h >= 1e-5,
                    "{k} {h:e} {o:?}"
                );
            }
        }
    }
}

/// Across the axis that is far out, the wall is known to the rounding of that axis: exactly the resolution stands
/// as near as the numbers there come to it, and what is thinner by more than that rounding does not.
#[test]
fn a_wall_across_the_far_axis_is_known_to_its_rounding() {
    for k in FAR {
        let rounding = scx_num::tol::rounding_of_copies(k).mm();
        let step = k * f64::EPSILON;
        for (t, stood) in [
            (1e-5, true),
            (1e-5 - step, true),
            (1e-5 - 1.5 * rounding, false),
        ] {
            let outer = [[k, 0.0], [k + 10.0, 0.0], [k + 10.0, 10.0], [k, 10.0]];
            let hole = [[k + t, 2.0], [k + t, 7.0], [k + 4.0, 7.0], [k + 4.0, 2.0]];
            assert_eq!(
                stands(&polygon(&outer), &polygon(&hole)),
                stood,
                "{k} {t:e}"
            );
        }
    }
}

/// A wall that leans by 3 in 5: its thickness is made of both coordinates, each by its share. `far` moves the
/// outline along the wall alone, so the wall crosses numbers as large as both its shares.
#[test]
fn a_leaning_wall_is_known_by_the_share_of_each_axis() {
    let (along, off) = ([0.8, 0.6], [-0.6, 0.8]);
    for far in [0.0, 1e5, FAR[0]] {
        let at = |a: f64, b: f64| {
            let a = a + far;
            [a * along[0] + b * off[0], a * along[1] + b * off[1]]
        };
        // the rounding of the wall's two coordinates, by hand: each its share of the direction across
        let rounding = 0.6 * scx_num::tol::rounding_of_copies(0.8 * (far + 10.0)).mm()
            + 0.8 * scx_num::tol::rounding_of_copies(0.6 * (far + 10.0) + 8.0).mm();
        for (t, stood) in [
            (1e-5 - 1.5 * rounding - 1e-9, false),
            (1e-5, true),
            (1.001e-5 + rounding, true),
        ] {
            let outer = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)];
            let hole = [at(2.0, t), at(2.0, 4.0), at(7.0, 4.0), at(7.0, t)];
            assert_eq!(
                stands(&polygon(&outer), &polygon(&hole)),
                stood,
                "{far} {t:e}"
            );
        }
    }
}

/// A slot's round end over a flat side, beside one and round a boss, far out along x: a wall across y is told by y,
/// one across x by x, and one about a common centre by the radii.
#[test]
fn an_arcs_wall_is_known_where_it_is_thinnest() {
    let arc = |c: [f64; 2], r: f64, up: f64| Segment::Arc {
        centre: Point2::new(c[0], c[1]),
        start: Point2::new(c[0] + up * r, c[1]),
        end: Point2::new(c[0] - up * r, c[1]),
        sense: Sense::Forward,
    };
    let disc = |c: [f64; 2], r: f64| vec![arc(c, r, 1.0), arc(c, r, -1.0)];
    for k in [0.0, 1e5, FAR[0], FAR[1]] {
        let side = polygon(&[[k, 0.0], [k + 10.0, 0.0], [k + 10.0, 10.0], [k, 10.0]]);
        for h in [9e-6, 9.8e-6, 9.95e-6, 1e-5, 1.001e-5] {
            let stood = h >= 1e-5;
            // over the flat side, and over the round of another disc
            assert_eq!(
                stands(&side, &disc([k + 5.0, 2.0 + h], 2.0)),
                stood,
                "flat {k} {h:e}"
            );
            let within = disc([k + 5.0, 0.0], 4.0);
            assert_eq!(
                stands(&within, &disc([k + 5.0, -2.0 + h], 2.0)),
                stood,
                "round {k} {h:e}"
            );
        }
        // about one centre, the radii as exact as the numbers so far out are
        let step = 1.0 / 1024.0;
        let ring = |t: f64| stands(&disc([k, 0.0], 2.0), &disc([k, 0.0], 2.0 - t));
        assert!(ring(step), "{k}");
        assert!(!ring(step / 128.0), "{k}");
        // and with circles, which state theirs
        assert!(self::ring(k, 0.0, 1e-5).is_ok(), "{k}");
        for t in [9.8e-6, 9.95e-6, 9.999e-6] {
            assert!(self::ring(k, 0.0, t).is_err(), "{k} {t:e}");
        }
    }
}

/// The quarters of a ring exactly the resolution thick, about a centre between the numbers so far out: each arc's
/// radius is known by its ends only.
#[test]
fn a_ring_of_quarters_is_known_by_their_ends() {
    let quarters = |c: [f64; 2], r: f64| -> Vec<Segment> {
        let at = [[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -r]]
            .map(|[x, y]| Point2::new(c[0] + x, c[1] + y));
        (0..4)
            .map(|i| Segment::Arc {
                centre: Point2::new(c[0], c[1]),
                start: at[i],
                end: at[(i + 1) % 4],
                sense: Sense::Forward,
            })
            .collect()
    };
    for x in [0.3, 17.3, 250.3, 1000.3, 1e4 + 0.3] {
        let ring = |t: f64| stands(&quarters([x, 0.7], 2.0), &quarters([x, 0.7], 2.0 - t));
        assert!(ring(1e-5), "{x}");
        assert!(!ring(9.99e-6), "{x}");
    }
}

/// A cubic beside a flat side, thinnest at its middle: `y = h + 3 u^2` on `x = k + 5 + 3 u`.
#[test]
fn a_cubics_wall_is_known_where_it_is_thinnest() {
    for k in [0.0, 1e5, FAR[0]] {
        let side = polygon(&[[k, 0.0], [k + 10.0, 0.0], [k + 10.0, 10.0], [k, 10.0]]);
        for h in [9e-6, 9.8e-6, 9.95e-6, 1e-5, 1.001e-5] {
            let p = |x: f64, y: f64| Point2::new(k + x, y);
            // the Bezier points of a parabola raised to a cubic
            let bow = Segment::Cubic {
                start: p(2.0, 3.0 + h),
                c1: p(4.0, h - 1.0),
                c2: p(6.0, h - 1.0),
                end: p(8.0, 3.0 + h),
            };
            let hole = vec![bow, Segment::line(p(8.0, 3.0 + h), p(2.0, 3.0 + h))];
            assert_eq!(stands(&side, &hole), h >= 1e-5, "{k} {h:e}");
        }
    }
}

/// Two arcs about one centre that no direction holds both of, their ends beside each other: the ends touch,
/// however little the radii differ.
#[test]
fn arcs_beside_each_other_about_one_centre_touch_at_their_ends() {
    let sector = |a: f64, r: f64| {
        let at = |a: f64| {
            let (s, c) = scx_num::fmath::sin_cos(a);
            Point2::new(r * c, r * s)
        };
        let arc = Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: at(a),
            end: at(a + 1.0),
            sense: Sense::Forward,
        };
        vec![arc, Segment::line(at(a + 1.0), at(a))]
    };
    for (turn, dr, touch) in [(1e-7, 1e-6, true), (1e-7, 2e-5, false), (1e-4, 1e-6, false)] {
        let (a, b) = (sector(0.0, 2.0), sector(1.0 + turn, 2.0 + dr));
        let pairs = touching_pairs(a, vec![b], Resolution::DEFAULT).unwrap();
        let arcs = pairs.iter().any(|(a, b)| (a.segment, b.segment) == (0, 0));
        assert_eq!(arcs, touch, "{turn:e} {dr:e}: {pairs:?}");
    }
}

/// A side far out on the axis across the wall says nothing about the wall, near the origin on both its sides: neither
/// another side, nor the far end of the wall's own.
#[test]
fn a_far_side_lends_a_near_wall_nothing() {
    for k in FAR {
        for h in [9e-6, 9.8e-6, 9.95e-6, 9.999_999e-6, 1e-5, 1.01e-5] {
            let outer = [[0.0, 0.0], [10.0, 0.0], [10.0, k], [0.0, k]];
            let hole = [[2.0, h], [2.0, 4.0], [7.0, 4.0], [7.0, h]];
            let swap = |p: &[[f64; 2]; 4]| p.map(|[x, y]| [y, x]);
            for (o, i) in [(outer, hole), (swap(&outer), swap(&hole))] {
                assert_eq!(stands(&polygon(&o), &polygon(&i)), h >= 1e-5, "{k} {h:e}");
            }
            // leaning by 3 in 5, from the origin out
            let at = |a: f64, b: f64| [a * 0.8 - b * 0.6, a * 0.6 + b * 0.8];
            let outer = [at(0.0, 0.0), at(k, 0.0), at(k, 10.0), at(0.0, 10.0)];
            let hole = [at(2.0, h), at(2.0, 4.0), at(7.0, 4.0), at(7.0, h)];
            // the far end is a rounding off the line, by its share at 7 less than 1e-14
            if (h - 1e-5).abs() > 1e-11 {
                assert_eq!(
                    stands(&polygon(&outer), &polygon(&hole)),
                    h > 1e-5,
                    "{k} {h:e}"
                );
            }
        }
    }
}

/// The look at an outline in other planes is asked for one unit at a time and ends at whichever is not granted, also
/// where the stop comes late; paid for or not it says the same, and where rounding holds nothing apart it asks for
/// nothing (review 1398M).
#[test]
fn the_look_in_other_planes_ends_where_it_is_not_granted() {
    let k = f64::from(1 << 25);
    let region = |h: f64| {
        let outer = [[2.0, k], [17.0, k], [17.0, k + 10.0], [2.0, k + 10.0]];
        let hole = |x: f64| {
            let [y0, y1] = [k + h, k + 3.0];
            polygon(&[[x, y0], [x, y1], [x + 2.0, y1], [x + 2.0, y0]])
        };
        let holes = vec![hole(4.0), hole(9.0)];
        Region::new(polygon(&outer), holes, Resolution::DEFAULT).unwrap()
    };
    let home = Frame::new(Point3::new(0.0, -k, 0.0), Vec3::Z, Vec3::X).unwrap();
    let held = region(9.997e-6);
    assert_eq!(held.told_by_rounding(), 6);
    // twelve corners in two planes, then the pairs: all six in both where they stand, the first in the second plane
    // where it is one place there
    for (frames, stands, whole) in [
        ([Frame::WORLD, Frame::WORLD], true, 24 + 12),
        ([Frame::WORLD, home], true, 24 + 12),
        ([home, home], false, 24 + 1),
    ] {
        assert_eq!(held.stands_in(&frames, 0.0).is_ok(), stands);
        for last in 0..=whole {
            let (stop, mut asked) = (Stop::new(), 0);
            let told: Result<_, Stopped> = held.stands_in_paid(&frames, 0.0, &mut |units| {
                assert_eq!(units, 1);
                if asked == last {
                    stop.set();
                }
                stop.check()?;
                asked += units;
                Ok(())
            });
            assert_eq!(asked, last);
            if last < whole {
                assert!(told.is_err(), "{last} of {whole}");
            } else {
                assert_eq!(told.unwrap(), held.stands_in(&frames, 0.0).map(|_| ()));
            }
        }
    }
    let clear = region(1.01e-5);
    assert_eq!(clear.told_by_rounding(), 0);
    let told: Result<_, Stopped> = clear.stands_in_paid(&[home], 0.0, &mut |_| Err(Stopped));
    assert_eq!(told, Ok(Ok(())));
}
