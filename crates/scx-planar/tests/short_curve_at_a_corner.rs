// Written for solidcorex. Apache-2.0.
//! A very short cubic or Bézier that leaves a sharp corner (#2705). Cut as chords, its second
//! chord came within the resolution of the side across the corner, and every operation on the
//! outline was undecided, wherever the cut was.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Region, RegionBooleanError, RegionOp, RegionPiece, Segment, boolean_chorded};

fn resolution(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

/// The point a fraction `t` of the way from `a` to `b`.
fn between(a: Point2, b: Point2, t: f64) -> Point2 {
    Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y))
}

/// The straight curve from `a` to `b` of the degree given: 3 a cubic, above it a Bézier.
fn curve(a: Point2, b: Point2, degree: u32) -> Segment {
    let n = f64::from(degree);
    let of: Vec<Point2> = (0..=degree)
        .map(|i| between(a, b, f64::from(i) / n))
        .collect();
    match of[..] {
        [p, q, r, s] => Segment::cubic(p, q, r, s),
        _ => Segment::bezier(&of).unwrap(),
    }
}

/// The corners of a wedge with its tip at the origin: the side along x from (4, 0), a short
/// stretch of `length` from the tip at `angle` to that side, and a corner far off.
fn corners(length: f64, angle: f64) -> [Point2; 4] {
    let e = Point2::new(length * cos(angle), length * sin(angle));
    let far = 0.5 * angle + 0.9;
    [
        Point2::new(4.0, 0.0),
        Point2::new(0.0, 0.0),
        e,
        Point2::new(e.x + 5.0 * cos(far), e.y + 5.0 * sin(far)),
    ]
}

/// The wedge as a region: its short stretch a curve, and with `both` also as long a piece of
/// the side before the tip; drawn either way round.
fn wedge(c: [Point2; 4], degree: u32, both: bool, turned: bool, res: Resolution) -> Region {
    let [side, tip, end, far] = c;
    let mut segs = if both {
        let k = Point2::new(tip.distance(end), 0.0);
        vec![Segment::line(side, k), curve(k, tip, degree)]
    } else {
        vec![Segment::line(side, tip)]
    };
    segs.push(curve(tip, end, degree));
    segs.push(Segment::line(end, far));
    segs.push(Segment::line(far, side));
    if turned {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    Region::new(segs, vec![], res).unwrap()
}

/// The area of the polygon `c`, and of its part with `y` at most `h`.
fn areas(c: &[Point2], h: f64) -> (f64, f64) {
    let shoelace = |c: &[Point2]| {
        let next = c.iter().cycle().skip(1);
        let twice: f64 = c.iter().zip(next).map(|(p, q)| p.x * q.y - q.x * p.y).sum();
        (0.5 * twice).abs()
    };
    let mut low = Vec::new();
    for (i, &p) in c.iter().enumerate() {
        let q = c[(i + 1) % c.len()];
        if p.y <= h {
            low.push(p);
        }
        if (p.y <= h) != (q.y <= h) {
            low.push(between(p, q, (h - p.y) / (q.y - p.y)));
        }
    }
    (shoelace(c), shoelace(&low))
}

/// The panel from -20 to 20 along x and -20 to `h` along y.
fn panel(h: f64, res: Resolution) -> Region {
    let p = [(-20.0, -20.0), (20.0, -20.0), (20.0, h), (-20.0, h)].map(|(x, y)| Point2::new(x, y));
    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    Region::new(sides.collect(), vec![], res).unwrap()
}

fn run(
    (a, b): (&Region, &Region),
    op: RegionOp,
    res: Resolution,
) -> Result<Vec<RegionPiece>, RegionBooleanError> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    boolean_chorded(&[a], &[b], op, res, &mut budget, &stop)
}

/// Lengths of 2 to 300 resolutions at corners from 0.05 to 2.5 radians, as a cubic and as a
/// Bézier of degree 5, at two resolutions. The panel's side crosses the wedge far from the tip.
/// The curves are straight, so every area is a polygon's.
#[test]
fn a_cut_far_from_the_corner_builds() {
    let h = 0.3;
    for zone in [1e-5, 1e-7] {
        let res = resolution(zone);
        let panel = panel(h, res);
        for lengths in [2.05, 2.5, 3.0, 5.0, 10.0, 23.0, 30.0, 60.0, 300.0] {
            for angle in [0.05, 0.2, 0.5, 1.0, 1.3, 1.6, 2.5] {
                for (degree, both, turned) in [
                    (3, false, false),
                    (3, false, true),
                    (3, true, false),
                    (3, true, true),
                    (5, false, false),
                    (5, true, true),
                ] {
                    let c = corners(lengths * zone, angle);
                    // no outline at the resolution: its end is not clear of the side
                    if c[2].y <= 1.01 * zone {
                        continue;
                    }
                    let (whole, low) = areas(&c, h);
                    let wedge = wedge(c, degree, both, turned, res);
                    let of = 40.0 * (20.0 + h);
                    for (pair, op, want) in [
                        ((&panel, &wedge), RegionOp::Subtract, of - low),
                        ((&wedge, &panel), RegionOp::Subtract, whole - low),
                        ((&panel, &wedge), RegionOp::Intersect, low),
                        ((&wedge, &panel), RegionOp::Union, of + whole - low),
                    ] {
                        let what = format!(
                            "{op:?} at {zone}: {lengths} long at {angle}, degree {degree}, \
                             both {both}, turned {turned}"
                        );
                        let got = run(pair, op, res).unwrap_or_else(|e| panic!("{what}: {e}"));
                        let got: f64 = got.iter().map(|p| p.region.area()).sum();
                        assert!((got - want).abs() <= 1e-9, "{what}: {got} not {want}");
                    }
                }
            }
        }
    }
}

/// A short curve that bows comes back exactly as it was given (a straight one as a line, at any
/// length).
#[test]
fn the_short_curve_is_kept_as_drawn() {
    let res = Resolution::DEFAULT;
    for length in [2.1e-5, 5e-5, 2.3e-4, 2e-3] {
        let [side, tip, end, far] = corners(length, 1.0);
        let bowed = |t: f64| {
            let p = between(tip, end, t);
            Point2::new(p.x - 0.1 * end.y, p.y + 0.1 * end.x)
        };
        let given = Segment::cubic(tip, bowed(1.0 / 3.0), bowed(2.0 / 3.0), end);
        let segs = vec![
            Segment::line(side, tip),
            given,
            Segment::line(end, far),
            Segment::line(far, side),
        ];
        let wedge = Region::new(segs, vec![], res).unwrap();
        let out = run((&wedge, &panel(0.3, res)), RegionOp::Intersect, res).unwrap();
        assert_eq!(out.len(), 1);
        let kept = out[0].region.outer().segments();
        let same = |s: &Segment| *s == given || *s == given.reversed();
        assert!(kept.iter().any(same), "{length}: {kept:?}");
    }
}

/// Two outlines that share the short curve, one of them without the sharp corner: what one
/// drops of its chord ends leaves the two curves one.
#[test]
fn outlines_that_share_the_short_curve_share_it_still() {
    let res = Resolution::DEFAULT;
    for length in [2.1e-5, 5e-5, 2.3e-4, 6e-4] {
        for angle in [0.2, 0.5, 1.0] {
            let c = corners(length, angle);
            if c[2].y <= 1.01e-5 {
                continue;
            }
            let one = wedge(c, 3, false, false, res);
            // the outside of the short curve: back along it, then round over the top
            let (left, top) = (Point2::new(-3.0, 0.0), Point2::new(-3.0, 6.0));
            let segs = vec![
                curve(c[2], c[1], 3),
                Segment::line(c[1], left),
                Segment::line(left, top),
                Segment::line(top, c[3]),
                Segment::line(c[3], c[2]),
            ];
            let two = Region::new(segs, vec![], res).unwrap();
            let sum = one.area() + two.area();
            let union = run((&one, &two), RegionOp::Union, res).unwrap();
            assert_eq!(union.len(), 1, "{length} at {angle}");
            assert!((union[0].region.area() - sum).abs() <= 1e-9);
            assert!(
                run((&one, &two), RegionOp::Intersect, res)
                    .unwrap()
                    .is_empty()
            );
        }
    }
}

/// What the cut uses is enough for it, and no less; a raised stop ends it. Each ends as itself.
#[test]
fn measuring_the_corner_is_paid_for() {
    let res = Resolution::DEFAULT;
    let wedge = wedge(corners(2.3e-4, 0.05), 3, true, false, res);
    let panel = panel(0.3, res);
    let ask = |budget: &mut Budget, stop: &Stop| {
        boolean_chorded(&[&panel], &[&wedge], RegionOp::Subtract, res, budget, stop)
    };
    let mut whole = Budget::unlimited();
    ask(&mut whole, &Stop::new()).unwrap();
    let used = whole.used();
    assert!(ask(&mut Budget::new(used), &Stop::new()).is_ok());
    for short in 0..used {
        let e = ask(&mut Budget::new(short), &Stop::new()).unwrap_err();
        assert!(
            matches!(e, RegionBooleanError::Exhausted(_)),
            "{short}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let e = ask(&mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, RegionBooleanError::Stopped);
}

/// The horn between the parabola `y = low x²` and `y = open x + high x²` from its tip at the
/// origin, where they make an angle of about `open`, to `x = 4`, each one cubic.
fn horn(low: f64, open: f64, high: f64, res: Resolution) -> Region {
    let parabola = |s: f64, k: f64| {
        let of = [
            (0.0, 0.0),
            (4.0 / 3.0, 4.0 * s / 3.0),
            (8.0 / 3.0, (8.0 * s + 16.0 * k) / 3.0),
            (4.0, 4.0 * s + 16.0 * k),
        ];
        let [p, q, r, e] = of.map(|(x, y)| Point2::new(x, y));
        Segment::cubic(p, q, r, e)
    };
    let (below, above) = (parabola(0.0, low), parabola(open, high));
    let segs = vec![
        below,
        Segment::line(below.end(), above.end()),
        above.reversed(),
    ];
    Region::new(segs, vec![], res).unwrap()
}

/// Two long curves that part slowly from a sharp tip, cut across near the tip and far from it:
/// every corner of the answer lies on one of the curves, and the area is the closed form.
#[test]
fn a_horn_is_cut_on_its_curves() {
    let res = Resolution::DEFAULT;
    for open in [0.01, 0.05, 0.3] {
        for (low, high) in [(0.1, 0.1), (0.1, 0.2), (-0.1, 0.1), (0.4, 0.4)] {
            let horn = horn(low, open, high, res);
            for cut in [0.01, 0.1, 0.3, 1.0, 3.0] {
                let p = [(-1.0, -9.0), (cut, -9.0), (cut, 9.0), (-1.0, 9.0)];
                let p = p.map(|(x, y)| Point2::new(x, y));
                let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
                let panel = Region::new(sides.collect(), vec![], res).unwrap();
                let what = format!("{low}, {high} open {open} cut at {cut}");
                let got = run((&horn, &panel), RegionOp::Intersect, res)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let area: f64 = got.iter().map(|p| p.region.area()).sum();
                let want = cut * cut * (open / 2.0 + (high - low) * cut / 3.0);
                assert!(
                    (area - want).abs() <= 2e-5 * cut,
                    "{what}: {area} not {want}"
                );
                for s in got.iter().flat_map(|p| p.region.outer().segments()) {
                    let p = s.start();
                    let off =
                        [(0.0, low), (open, high)].map(|(s, k)| (p.y - p.x * (s + k * p.x)).abs());
                    assert!(off[0].min(off[1]) <= 2e-5, "{what}: a corner at {p:?}");
                }
            }
        }
    }
}
