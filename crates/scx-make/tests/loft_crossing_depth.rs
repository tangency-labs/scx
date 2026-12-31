// Written for solidcorex. Apache-2.0.
//! What a loft refused for crossing walls says of the crossing, where it is and how deep, and that a
//! crossing no deeper than the resolution is no reason to refuse (issue 1477).
//!
//! **Truth.** Two sections in parallel planes differ in one side only, a cubic from (0, 0) to
//! (10, y1) with the control points (0, 0), (c, 0), (10 - c, y1), (10, y1): `y1` is -3 below and 6
//! above. In `t = s - 1 / 2` both run along x at `3 (5 - c / 2 + (6 c - 20) t^2)`. For `c = 10 + e`
//! that is backwards for `|t| < t0 = sqrt(1.5 e / (120 + 18 e))`, over `b = 2 e t0` in all, while both
//! go on along y, one down and one up. The ruled wall between them holds each point (x(t), y(t)
//! (9 v - 3)): at v = 1 / 3, z = 10 / 3, it is the line y = 0, run over three times where x(t) goes
//! back. Its three layers there lie one way round below that line and the other way round above it, so
//! they cross in it, and lie over each other for the length `b`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Located, Locus};
use scx_check::{Class, Scope};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftError, LoftRefusal, LoftRules, Section, SectionPoint, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Bezier, Segment};

const LOW: f64 = -3.0;
const HIGH: f64 = 6.0;

/// The length the cubic of `c = 10 + e` runs back for.
fn back(e: f64) -> f64 {
    2.0 * e * (1.5 * e / (120.0 + 18.0 * e)).sqrt()
}

/// The `e` whose cubic runs back for `b`.
fn with_back(b: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 5.0);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if back(mid) < b { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

/// The section at `z` whose curved side goes to `y`, drawn from its corner `first`; `mirrored` in x.
fn section(z: f64, y: f64, e: f64, first: usize, mirrored: bool) -> Section {
    let p = |x: f64, y: f64| Point2::new(if mirrored { -x } else { x }, y);
    let c = 10.0 + e;
    let mut sides = vec![
        Segment::Cubic {
            start: p(0.0, 0.0),
            c1: p(c, 0.0),
            c2: p(10.0 - c, y),
            end: p(10.0, y),
        },
        Segment::line(p(10.0, y), p(30.0, y)),
        Segment::line(p(30.0, y), p(30.0, 30.0)),
        Segment::line(p(30.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    sides.rotate_left(first);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, sides)
}

fn lofted(sections: &[Section]) -> Result<Brep, MakeError> {
    let doc = Document::default();
    loft(
        sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .map(|m| m.body)
}

/// The area under the curved side, from y = 0 down to it, over x from 0 to 10, and the rest.
fn area(y: f64, e: f64) -> f64 {
    // The cubic's y is y1 (3 s^2 - 2 s^3); its integral over dx = x' ds with
    // x' = 3 (c (1 - s)^2 + 2 (10 - 2 c) s (1 - s) + c s^2), by Simpson's rule on a polynomial of
    // degree 5, in 64 parts.
    let c = 10.0 + e;
    let f = |s: f64| {
        let r = 1.0 - s;
        y * s * s * (3.0 - 2.0 * s) * 3.0 * (c * r * r + 2.0 * (10.0 - 2.0 * c) * s * r + c * s * s)
    };
    let n = 256;
    let h = 1.0 / f64::from(n);
    let under: f64 = (0..n)
        .map(|i| f64::from(i) * h)
        .map(|s| (f(s) + 4.0 * f(s + 0.5 * h) + f(s + h)) * h / 6.0)
        .sum();
    900.0 - under - 20.0 * y
}

#[test]
fn a_fold_says_where_it_is_and_how_deep() {
    for b in [2.0e-5, 5.0e-4, 9.0e-4, 0.03, 1.0] {
        let e = with_back(b);
        for first in 0..5 {
            for mirrored in [false, true] {
                let sections = [
                    section(0.0, LOW, e, first, mirrored),
                    section(10.0, HIGH, e, 0, mirrored),
                ];
                let got = lofted(&sections).map(|b| b.faces().count());
                let Err(error) = got else {
                    panic!("{b} {first}: {got:?}");
                };
                let text = error.to_string();
                let error_place = error.loci();
                let MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold {
                    section: 0,
                    place,
                    by,
                })) = error
                else {
                    panic!("{b} {first}: {error:?}");
                };
                assert!((by - b).abs() < 1e-3 * b, "{b} {first}: {by}");
                let x = if mirrored { -5.0 } else { 5.0 };
                let want = Point3::new(x, 0.0, 10.0 / 3.0);
                assert!(
                    place.distance(want) < 1e-6 + b,
                    "{b} {first} {mirrored}: {place:?}"
                );
                assert!(text.contains(" mm near ("), "{text}");
                assert_eq!(error_place, [Locus::Point(place)]);
            }
        }
    }
}

/// The curved side in two halves of degree 6 that stand still where they meet, `t = -r^2 / 2` before
/// the middle and `r^2 / 2` after it: the same curve, no speed at its middle, and there is no way
/// to tell from there how thin the wall is. The fold is found and placed as before.
#[test]
fn a_fold_whose_middle_stands_still_is_found() {
    // The Bezier points of c0 + c2 r^2 + c4 r^4 + c6 r^6.
    let raised = |c: [f64; 4]| {
        let over = |i: usize, k: usize| {
            let choose = |n: usize| (0..k).fold(1.0, |x, j| x * (n as f64 - j as f64));
            choose(i) / choose(6)
        };
        [0, 1, 2, 3, 4, 5, 6].map(|i| (0..4).map(|m| c[m] * over(i, 2 * m)).sum::<f64>())
    };
    let halves = |y: f64, e: f64| {
        let c = 10.0 + e;
        let (x, up) = (
            [5.0, 3.0 * (5.0 - 0.5 * c), 0.0, 6.0 * c - 20.0],
            [0.5 * y, 1.5 * y, 0.0, -2.0 * y],
        );
        [-1.0, 1.0].map(|way: f64| {
            let of = |c: [f64; 4]| {
                let h = 0.5 * way;
                raised([c[0], c[1] * h, c[2] * h * h, c[3] * h * h * h])
            };
            let (x, y) = (of(x), of(up));
            let mut points: Vec<Point2> = (0..7).map(|i| Point2::new(x[i], y[i])).collect();
            if way < 0.0 {
                points.reverse();
            }
            Segment::Bezier(Bezier::new(&points).unwrap())
        })
    };
    for b in [5.0e-4, 0.03, 1.0] {
        let e = with_back(b);
        let sections = [(0.0, LOW), (10.0, HIGH)].map(|(z, y)| {
            let whole = section(z, y, e, 0, false);
            let mut sides = halves(y, e).to_vec();
            sides.extend_from_slice(&whole.segments[1..]);
            let joins = (0..sides.len()).map(|i| i == 1).collect();
            Section::new(whole.frame, sides).with_joins(joins)
        });
        // Runs are paired by their lengths: the corners are held corner to corner.
        let corner = |segment| {
            let fraction = 0.0;
            vec![SectionPoint { segment, fraction }; 2]
        };
        let how =
            Loft::new(LoftRules::as_saved()).with_connectors([0, 2, 3, 4, 5].map(corner).to_vec());
        let doc = Document::default();
        let got = loft(&sections, &how, &mut PlainCx::new().cx(&doc));
        let got = got.map(|m| m.body.faces().count());
        let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold { place, by, .. }))) =
            got
        else {
            panic!("{b}: {got:?}");
        };
        assert!((by - b).abs() < 1e-2 * b, "{b}: {by}");
        let want = Point3::new(5.0, 0.0, 10.0 / 3.0);
        assert!(place.distance(want) < 0.02, "{b}: {place:?}");
    }
}

/// The Bezier points, of degree 6, of the polynomial `c0 + c1 t + c2 t^2 + c3 t^3` where `t` is
/// `k r^power`.
fn sextic(c: [f64; 4], k: f64, power: usize) -> [f64; 7] {
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |x, j| x * (n - j) as f64 / (j + 1) as f64);
    core::array::from_fn(|i| {
        (0..4)
            .filter(|m| m * power <= i)
            .map(|m| {
                let r = m * power;
                c[m] * fmath::powi(k, m as i32) * choose(i, r) / choose(6, r)
            })
            .sum()
    })
}

/// The body lofted between the two sections of a fold `b` deep, their curved sides in two halves of
/// degree 6, each with `t` going from its middle as `r^power / 2`.
fn in_halves(b: f64, powers: [usize; 2], swapped: bool) -> Result<Brep, MakeError> {
    let e = with_back(b);
    let c = 10.0 + e;
    let mut sections = [(0.0, LOW), (10.0, HIGH)].map(|(z, y)| {
        let x = [5.0, 3.0 * (5.0 - 0.5 * c), 0.0, 6.0 * c - 20.0];
        let up = [0.5 * y, 1.5 * y, 0.0, -2.0 * y];
        let whole = section(z, y, e, 0, false);
        let mut sides: Vec<Segment> = [-0.5, 0.5]
            .iter()
            .zip(powers)
            .map(|(&k, power)| {
                let (x, y) = (sextic(x, k, power), sextic(up, k, power));
                let mut points: Vec<Point2> = (0..7).map(|i| Point2::new(x[i], y[i])).collect();
                if k < 0.0 {
                    points.reverse();
                }
                Segment::Bezier(Bezier::new(&points).unwrap())
            })
            .collect();
        sides.extend_from_slice(&whole.segments[1..]);
        let joins = (0..sides.len()).map(|i| i == 1).collect();
        Section::new(whole.frame, sides).with_joins(joins)
    });
    if swapped {
        sections.reverse();
    }
    let corner = |segment| {
        let fraction = 0.0;
        vec![SectionPoint { segment, fraction }; 2]
    };
    let how =
        Loft::new(LoftRules::as_saved()).with_connectors([0, 2, 3, 4, 5].map(corner).to_vec());
    let doc = Document::default();
    loft(&sections, &how, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

/// A half that stands still where it meets the other, of another speed there: the depth read at
/// places is too small, and the two walls' edges have no direction at the joint. (A fold 1.01e-5
/// deep was built so, with four findings.) No such fold is let go, however shallow.
#[test]
fn a_fold_at_a_joint_without_speed_is_refused() {
    for b in [1e-7, 8.0e-6, 1.01e-5, 1.2e-5, 5.0e-4] {
        for powers in [[2, 1], [1, 2], [2, 2]] {
            for swapped in [false, true] {
                let got = in_halves(b, powers, swapped).map(|b| b.faces().count());
                assert!(
                    matches!(
                        got,
                        Err(MakeError::Loft(LoftError::Refused(
                            LoftRefusal::WallsFold { .. }
                        )))
                    ),
                    "{b} {powers:?} {swapped}: {got:?}"
                );
            }
        }
    }
}

/// The halves at an even speed: a joint in the fold is no reason to refuse it, its depth is.
#[test]
fn a_fold_at_a_joint_with_speed_goes_by_its_depth() {
    for swapped in [false, true] {
        for b in [1.0e-6, 8.0e-6, 9.9e-6] {
            let body = in_halves(b, [1, 1], swapped).unwrap_or_else(|e| panic!("{b}: {e}"));
            let doc = Document::default();
            let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{b}: {found:?}");
        }
        for b in [1.001e-5, 1.01e-5, 1.2e-5] {
            let got = in_halves(b, [1, 1], swapped).map(|b| b.faces().count());
            let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold { by, .. }))) = got
            else {
                panic!("{b}: {got:?}");
            };
            assert!((by - b).abs() < 1e-2 * b, "{b}: {by}");
        }
    }
}

/// `of` with every point (x, y) moved to (x, y + k x), then turned by `turn` about z and moved by `to`.
fn sheared(of: &Section, k: f64, turn: f64, to: [f64; 2]) -> Section {
    let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
    let at = |p: Point2| {
        let (x, y) = (p.x, p.y + k * p.x);
        Point2::new(cos * x - sin * y + to[0], sin * x + cos * y + to[1])
    };
    let segments = (of.segments.iter())
        .map(|s| match *s {
            Segment::Cubic { start, c1, c2, end } => Segment::Cubic {
                start: at(start),
                c1: at(c1),
                c2: at(c2),
                end: at(end),
            },
            ref s => Segment::line(at(s.start()), at(s.end())),
        })
        .collect();
    Section::new(of.frame, segments)
}

/// The same sections sheared: where the wall lies over itself it runs along (1, k), so a fold `b` deep
/// is one `b sqrt(1 + k^2)` deep there. That length decides, not the one along the x axis, square to
/// which the two sections part. (A fold 6e-6 along x and 1.34e-5 long was built, with a finding.) For `k`
/// 1 and 2 the side's control points turn right back on themselves, and the full check reads any fold of
/// such a net as a flaw: there the refusal stays, however shallow the fold.
#[test]
fn a_sheared_fold_goes_by_its_depth_in_space() {
    let depth = |b: f64, k: f64| b * (1.0 + k * k).sqrt();
    for k in [0.0, 0.3, -0.8, 1.0, 2.0] {
        for b in [4.0e-6, 6.0e-6, 9.5e-6, 1.1e-5] {
            for (first, turn, to) in [
                (0, 0.0, [0.0, 0.0]),
                (2, 0.0, [0.0, 0.0]),
                (0, 0.7, [300.0, -200.0]),
            ] {
                let e = with_back(b);
                let sections = [(0.0, LOW, first), (10.0, HIGH, 0)]
                    .map(|(z, y, first)| sheared(&section(z, y, e, first, false), k, turn, to));
                let what = format!("k {k}, {b}, first {first}, turned by {turn}");
                let got = lofted(&sections);
                if depth(b, k) < 1e-5 && k < 1.0 {
                    let body = got.unwrap_or_else(|e| panic!("{what}: {e}"));
                    let doc = Document::default();
                    let mut cx = PlainCx::new();
                    let found = scx_check::check(&body, &mut cx.cx(&doc), Scope::Full).unwrap();
                    assert!(found.list.is_empty(), "{what}: {found:?}");
                } else {
                    let got = got.map(|b| b.faces().count());
                    let Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold {
                        by, ..
                    }))) = got
                    else {
                        panic!("{what}: {got:?}");
                    };
                    assert!(
                        (by - depth(b, k)).abs() < 1e-2 * depth(b, k),
                        "{what}: {by}"
                    );
                }
            }
        }
    }
}

/// The polynomial with the coefficients `c` at `t`.
fn poly(c: &[f64], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |sum, c| sum * t + c)
}

/// The side from (0, 0) to (10, y) whose x turns back between `turns[0]` and `turns[1]` and between
/// `turns[2]` and `turns[3]` of its parameter less a half, while y goes on evenly: x is
/// `10 (F(t) - F(-1/2)) / (F(1/2) - F(-1/2))`, `F'` the product of `t - turns[i]`. With it, `x(t)`.
fn twice_back(turns: [f64; 4]) -> ([f64; 6], impl Fn(f64) -> f64) {
    let mut slope = vec![1.0];
    for r in turns {
        let up = core::iter::once(0.0).chain(slope.iter().copied());
        let down = slope.iter().map(|c| -r * c).chain([0.0]);
        slope = up.zip(down).map(|(a, b)| a + b).collect();
    }
    let mut c = vec![0.0];
    c.extend(slope.iter().zip(1_u32..).map(|(c, k)| c / f64::from(k)));
    let (lo, hi) = (poly(&c, -0.5), poly(&c, 0.5));
    c[0] -= lo;
    for c in &mut c {
        *c *= 10.0 / (hi - lo);
    }
    // The Bezier point i is the polynomial's blossom at i times 1/2 and 5 - i times -1/2: each t^m gives
    // the mean of the products of m of them.
    let points = core::array::from_fn(|i| {
        let mut sums = vec![1.0];
        for j in 0..5 {
            let t = if j < i { 0.5 } else { -0.5 };
            let more = core::iter::once(0.0).chain(sums.iter().map(|s| s * t));
            let same = sums.iter().copied().chain([0.0]);
            sums = more.zip(same).map(|(a, b)| a + b).collect();
        }
        let choose = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];
        (0..6).map(|m| c[m] * sums[m] / choose[m]).sum()
    });
    (points, move |t| poly(&c, t))
}

/// The body lofted from a section whose side goes to y = -10 to one where it goes to 10, x the same; that
/// side is drawn as two, held corner to corner in its middle, where it is `parted`.
fn folded_twice(x: [f64; 6], parted: bool) -> Result<Brep, MakeError> {
    let sections = [(0.0, -10.0), (10.0, 10.0)].map(|(z, y)| {
        let whole = section(z, y, 0.0, 0, false);
        let mut sides = whole.segments.clone();
        let points: Vec<Point2> = (x.iter().zip(0_u32..))
            .map(|(&x, i)| Point2::new(x, y * f64::from(i) / 5.0))
            .collect();
        if parted {
            // De Casteljau's points at 1 / 2: the first of each row, and the last.
            let (mut row, mut first, mut last) = (points, Vec::new(), Vec::new());
            while !row.is_empty() {
                first.push(row[0]);
                last.push(row[row.len() - 1]);
                row = (row.windows(2))
                    .map(|w| Point2::new(0.5 * (w[0].x + w[1].x), 0.5 * (w[0].y + w[1].y)))
                    .collect();
            }
            last.reverse();
            let halves = [first, last].map(|p| Segment::Bezier(Bezier::new(&p).unwrap()));
            sides.splice(0..1, halves);
        } else {
            sides[0] = Segment::Bezier(Bezier::new(&points).unwrap());
        }
        Section::new(whole.frame, sides)
    });
    let corner = |segment| {
        let fraction = 0.0;
        vec![SectionPoint { segment, fraction }; 2]
    };
    let how = Loft::new(LoftRules::as_saved())
        .with_connectors((0..5 + usize::from(parted)).map(corner).collect());
    let doc = Document::default();
    loft(&sections, &how, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

/// A wall that folds twice, each time thinner than the resolution. In the slice halfway up, the line
/// y = 0, x runs back twice, and one loop may take in both folds: what counts is how far all of the
/// wall runs back. (Two folds 7.34e-6 deep with one loop 1.306e-5 wide were built, with no finding.)
#[test]
fn two_folds_of_a_wall_share_one_resolution() {
    let near = |b: f64| [-b, -0.01, 0.01, b];
    // Each about one of the 33 samples, 3 / 16 to either side of the middle.
    let apart = |w: f64| [-0.1875 - w, -0.1875 + w, 0.1875 - w, 0.1875 + w];
    // The second fold lies between two samples, and none sees it.
    let unseen = [-0.1895, -0.1855, 0.192, 0.212];
    for (turns, parted, built) in [
        (near(0.035), false, true),
        (near(0.039), false, false),
        (near(0.042), false, false),
        (apart(0.0021), false, true),
        (apart(0.0030), false, false),
        (unseen, false, false),
        // One fold in each of two walls that meet: one loop takes in both unless they are apart.
        (near(0.039), true, false),
        (apart(0.0021), true, true),
        (apart(0.0030), true, true),
    ] {
        let (points, x) = twice_back(turns);
        let deep = [x(turns[0]) - x(turns[1]), x(turns[2]) - x(turns[3])];
        assert!(deep.iter().all(|&d| d > 1e-6), "{turns:?}: {deep:?}");
        if !parted {
            assert_eq!(deep[0] + deep[1] < 1e-5, built, "{turns:?}: {deep:?}");
        }
        match folded_twice(points, parted) {
            Ok(body) if built => {
                assert_eq!(body.faces().count(), 7 + usize::from(parted));
                let doc = Document::default();
                let mut cx = PlainCx::new();
                let found = scx_check::check(&body, &mut cx.cx(&doc), Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{turns:?}: {found:?}");
            }
            Err(MakeError::Loft(LoftError::Refused(LoftRefusal::WallsFold { .. }))) if !built => {}
            got => panic!("{turns:?} {parted}: {:?}", got.map(|b| b.faces().count())),
        }
    }
    // The case the rule was found wanting on, by its control points.
    let (points, _) = twice_back(near(0.039));
    let found = [
        0.0,
        10.043599962402688,
        -0.06549834985012648,
        10.065498349850127,
        -0.0435999624026886,
        10.0,
    ];
    for (a, b) in points.iter().zip(found) {
        assert!((a - b).abs() < 1e-12, "{points:?}");
    }
}

/// The body lofted between two sections in the planes of `frames`, whose side goes to y = -10 below and to
/// 10 above, x running to `10 k` in both and back for `b` on its way.
fn between(frames: [Frame; 2], b: f64, k: f64) -> Result<Brep, MakeError> {
    let e = with_back(b / k);
    let mut sections = [-10.0, 10.0].map(|y| {
        let mut sides = section(0.0, y, 0.0, 0, false).segments;
        let points: Vec<Point2> = ([0.0, 10.0 + e, -e, 10.0].iter().zip(0_u32..))
            .map(|(&x, i)| Point2::new(k * x, y * f64::from(i) / 3.0))
            .collect();
        sides[0] = Segment::Bezier(Bezier::new(&points).unwrap());
        sides[1] = Segment::line(points[3], Point2::new(30.0, y));
        Section::new(Frame::WORLD, sides)
    });
    for (s, frame) in sections.iter_mut().zip(frames) {
        s.frame = frame;
    }
    let corner = |segment| {
        let fraction = 0.0;
        vec![SectionPoint { segment, fraction }; 2]
    };
    let how = Loft::new(LoftRules::as_saved()).with_connectors((0..5).map(corner).collect());
    let doc = Document::default();
    loft(&sections, &how, &mut PlainCx::new().cx(&doc)).map(|m| m.body)
}

/// Far from the origin the wall's points are rounded, and a way read off them tips out of the sections'
/// plane. 1e10 mm up, a loop 1.0001e-5 wide counted as narrower than the resolution and was built. The
/// sections' own points are still exact there, but for one common height each. To the side they are rounded
/// too, and the fold is as deep as they then make it.
#[test]
fn a_fold_deeper_than_the_resolution_is_refused_far_from_the_origin() {
    let at = |o: [f64; 3], b: f64| {
        let frames = [0.0, 10.0].map(|up| {
            let origin = Point3::new(o[0], o[1], o[2] + up);
            Frame::new(origin, Vec3::Z, Vec3::X).unwrap()
        });
        between(frames, b, 0.05).map(|b| b.faces().count())
    };
    let refused = |o: [f64; 3], b: f64| {
        let got = at(o, b);
        assert!(
            matches!(
                got,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::WallsFold { .. }
                )))
            ),
            "{o:?}, {b}: {got:?}"
        );
    };
    for z in [0.0, 1e6, 1e8, 1e9, 10_000_000_006.172_84] {
        for z in [z, -z] {
            for b in [1.0001e-5, 1.001e-5, 1.1e-5] {
                refused([0.0, 0.0, z], b);
            }
        }
    }
    for (far, b) in [(1e6, 1.001e-5), (1e8, 1.1e-5), (1e9, 2.0e-5)] {
        for far in [far, -far] {
            for o in [[far, 0.0, 0.0], [0.0, far, 0.0], [far, -far, far]] {
                refused(o, b);
            }
        }
    }
    // The control, and that height alone takes nothing from a shallow one.
    for z in [0.0, 1e6, -1e6] {
        assert_eq!(at([0.0, 0.0, z], 9.9e-6).unwrap(), 7, "{z}");
    }
}

/// Between sections that are tilted by a hair, places at different shares of the way from the one to the
/// other lie at one height, and the wall meets itself across its slices: 100 mm to the side a tilt of 1e-7
/// makes a fold of 9.99e-6 a loop 1.003e-5 wide, one of 5e-7 a loop 1.019e-5 wide and a body the full check
/// finds faults in. Parallel sections turned alike stay parallel but for rounding.
#[test]
fn a_shallow_fold_between_tilted_sections_is_refused() {
    let built = |got: Result<Brep, MakeError>, what: &str| {
        let body = got.unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(body.faces().count(), 7, "{what}");
        let doc = Document::default();
        let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {found:?}");
    };
    for (aside, b) in [(100.0, 9.99e-6), (5000.0, 9.9e-6)] {
        for w in [0.0, 1e-7, 5e-7, -5e-7] {
            let upper = Frame::new(
                Point3::new(aside, 0.0, 10.0),
                Vec3::new(0.0, -w, 1.0),
                Vec3::X,
            );
            let got = between([Frame::WORLD, upper.unwrap()], b, 1.0);
            let what = format!("{aside} aside, tilted by {w}");
            if w == 0.0 {
                built(got, &what);
            } else {
                let got = got.map(|b| b.faces().count());
                assert!(
                    matches!(
                        got,
                        Err(MakeError::Loft(LoftError::Refused(
                            LoftRefusal::WallsFold { .. }
                        )))
                    ),
                    "{what}: {got:?}"
                );
            }
        }
    }
    for (z, x) in [
        (Vec3::new(1.0, 2.0, 3.0), Vec3::X),
        (Vec3::new(0.0, -0.5, 0.75_f64.sqrt()), Vec3::X),
        (Vec3::new(-0.3, 0.1, 0.2), Vec3::Y),
    ] {
        for origin in [Point3::ORIGIN, Point3::new(5000.0, -3000.0, 2000.0)] {
            let lower = Frame::new(origin, z, x).unwrap();
            let up = *lower.z() * 10.0 + *lower.x() * 30.0;
            let upper = Frame::new(origin + up, z, x).unwrap();
            let what = format!("both along {z:?} from {origin:?}");
            built(between([lower, upper], 9.0e-6, 1.0), &what);
        }
    }
}

#[test]
fn a_fold_no_deeper_than_the_resolution_is_built() {
    // At 0 the wall stops at one point and does not run back.
    for b in [0.0, 1e-9, 1e-7, 1e-6, 5.0e-6, 9.0e-6, 9.99e-6] {
        let e = with_back(b);
        for first in 0..5 {
            let sections = [
                section(0.0, LOW, e, first, false),
                section(10.0, HIGH, e, 0, false),
            ];
            let body = lofted(&sections).unwrap_or_else(|e| panic!("{b} {first}: {e}"));
            let doc = Document::default();
            let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.list.is_empty(), "{b} {first}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{b} {first}");
            let tol = RelAccuracy::new(1e-9).unwrap();
            let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
            let v = volume(&body, tol, &mut Scratch::new(), budget, stop);
            let v = v.unwrap().value;
            // Every slice's area is linear in v: x does not change with it, and y does so.
            let want = 5.0 * (area(LOW, e) + area(HIGH, e));
            assert!((v - want).abs() < 1e-6 * want, "{b} {first}: {v} {want}");
        }
    }
}
