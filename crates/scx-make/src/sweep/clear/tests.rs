// Written for solidcorex. Apache-2.0.
//! "Outlines apart": its bound holds every section, and its answers don't turn on the order.

use scx_base::hash::Rng;
use scx_num::budget::{Stop, Stopped};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_planar::Segment;

use super::*;

/// Steps the frame is carried in along a span.
const STEPS: usize = 2000;

/// A point, the unit tangent and the curvature of the cubic `c` at `t`.
fn at(c: &[Point3; 4], t: f64) -> (Point3, Vec3, f64) {
    let s = 1.0 - t;
    let [a, b, d, e] = c.map(Point3::to_vec);
    let on = a * (s * s * s) + b * (3.0 * s * s * t) + d * (3.0 * s * t * t) + e * (t * t * t);
    let first = ((b - a) * (s * s) + (d - b) * (2.0 * s * t) + (e - d) * (t * t)) * 3.0;
    let second = ((d - b * 2.0 + a) * s + (e - d * 2.0 + b) * t) * 6.0;
    let speed = first.length();
    (
        Point3::ORIGIN + on,
        first * (1.0 / speed),
        first.cross(second).length() / (speed * speed * speed),
    )
}

/// The frames along `c` from `start`, each the one before turned by the least turn of the tangent.
fn carried(c: &[Point3; 4], start: Rotation) -> Vec<Rotation> {
    #[allow(clippy::cast_precision_loss)]
    let tangent = |i: usize| at(c, i as f64 / STEPS as f64).1;
    let mut out = vec![start];
    let mut frame = start;
    for i in 0..STEPS {
        if let Some((turn, _)) = least((tangent(i), 0.0), (tangent(i + 1), 0.0)) {
            frame = turn.after(&frame);
        }
        out.push(frame);
    }
    out
}

fn bar() -> Vec<Segment> {
    let c = [(-0.5, -1.0), (1.5, -1.0), (1.5, 5.0), (-0.5, 4.0)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// Any part of a bent and twisted cubic: every corner of every section lies within the bound along
/// any direction, whether the part is the whole span or a hundredth of it.
#[test]
fn no_section_reaches_past_the_bound() {
    let mut rng = Rng::new(14078);
    let mut pick = |by: f64| (2.0 * rng.next_f64() - 1.0) * by;
    let plane = Frame::new(
        Point3::new(0.3, 0.2, 0.1),
        Vec3::new(0.2, 0.1, 1.0),
        Vec3::X,
    )
    .unwrap();
    let way = Vec3::Z.normalized().unwrap();
    let outline = Outline::of(&bar(), &plane, (Point3::ORIGIN, way), &mut free);
    let outline = outline.unwrap().unwrap();
    let corners: Vec<Vec3> = [(-0.5, -1.0), (1.5, -1.0), (1.5, 5.0), (-0.5, 4.0)]
        .iter()
        .map(|&(x, y)| plane.origin().to_vec() + plane.x().as_vec() * x + plane.y().as_vec() * y)
        .collect();
    let (mut closest, mut read) = (f64::INFINITY, 0);
    for _ in 0..40 {
        let c = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 4.0),
            Point3::new(pick(3.0), pick(3.0), 8.0),
            Point3::new(pick(6.0), pick(6.0), 12.0),
        ];
        // the path's start's section, turned about the tangent as an earlier stretch may have
        let start = Rotation::about(way, pick(3.0));
        let frames = carried(&c, start);
        #[allow(clippy::cast_precision_loss)]
        let t = |i: usize| i as f64 / STEPS as f64;
        let kappa = (0..=STEPS).map(|i| at(&c, t(i)).2).fold(0.0, f64::max) * 1.0001;
        let mut path = Stretches::new();
        path.span_framed(
            &c.map(|p| [p.x, p.y, p.z, 1.0]),
            (
                start.apply(plane.z().as_vec()),
                frames[STEPS].apply(plane.z().as_vec()),
            ),
            Some((start, frames[STEPS])),
            kappa,
            [0.0, 1.0],
        )
        .unwrap();
        // the same span as the skin's stations cut it, 20 pieces with their own frames
        let mut cut = Stretches::new();
        for i in 0..20 {
            let (a, b) = (i * 100, (i + 1) * 100);
            let Course::Span { h, .. } = path.list[0].sub(t(a), t(b)).course else {
                unreachable!()
            };
            let normal = |i: usize| frames[i].apply(plane.z().as_vec());
            let (ends, held) = ((normal(a), normal(b)), (frames[a], frames[b]));
            cut.span_framed(&h[..4], ends, Some(held), kappa, [t(a), t(b)])
                .unwrap();
        }
        let (tree, turns) = (Tree::new(&cut.list), Turns::over(&cut.list));
        let whole = path.list[0];
        for (from, to, run) in [
            (0, STEPS, false),
            (500, 1500, false),
            (700, 720, false),
            (1980, 2000, false),
            (700, 800, false),
            (0, 300, true),
            (600, 900, true),
            (1800, 2000, true),
        ] {
            let part = if to - from == STEPS {
                whole
            } else if to - from == 100 {
                cut.list[from / 100]
            } else {
                whole.sub(t(from), t(to))
            };
            let (hull, n) = part.hull();
            let part = if run {
                turns.run(&cut.list, &tree, from / 100, to / 100)
            } else {
                part.carried(&hull[..n])
            };
            let Some(part) = part else {
                assert!(kappa * whole.length > 1.0);
                continue;
            };
            read += usize::from(run);
            for _ in 0..20 {
                let d = Vec3::new(pick(1.0), pick(1.0), pick(1.0))
                    .normalized()
                    .unwrap();
                let d = d.as_vec();
                let most = outline.most(&part, d);
                let real = (from..=to)
                    .flat_map(|i| {
                        let p = at(&c, t(i)).0;
                        let m = frames[i];
                        corners
                            .iter()
                            .map(move |&w| d.dot((p + m.apply(w)).to_vec()))
                    })
                    .fold(f64::NEG_INFINITY, f64::max);
                // the frames here are carried in steps, good to about 1e-7
                assert!(real <= most + 1e-6, "{from}..{to}: {real} past {most}");
                if to - from == 100 {
                    closest = closest.min(most - real);
                }
            }
        }
    }
    // and a stretch as the skin cuts it is read closely
    assert!(closest < 0.05, "{closest}");
    assert!(read > 20, "{read}");
}

/// Two bars side by side 0.01 apart are told apart, 0.01 into each other they aren't, whichever
/// comes first; a side's direction or its start corner changes nothing.
#[test]
fn two_sections_side_by_side_are_told_apart_either_way_round() {
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let way = Vec3::Z.normalized().unwrap();
    let mut sides = bar();
    for turned in 0..8 {
        sides.rotate_left(1);
        if turned == 4 {
            sides = sides.iter().rev().map(Segment::reversed).collect();
        }
        let outline = Outline::of(&sides, &plane, (Point3::ORIGIN, way), &mut free);
        let outline = outline.unwrap().unwrap();
        for (gap, told) in [(0.01, true), (-0.01, false), (0.0, false)] {
            for x in [2.0 + gap, -2.0 - gap] {
                let hulls = [0.0, x].map(|x| [Point3::new(x, 0.0, 0.0), Point3::new(x, 0.0, 3.0)]);
                let [a, b] = [0, 1].map(|i| Carried {
                    from: hulls[i][0],
                    tangent: (Vec3::Z, 0.0),
                    hull: &hulls[i],
                    frame: Rotation::IDENTITY,
                    turn: 0.0,
                    spin: 0.0,
                    long: 0.0,
                    strays: 0.0,
                });
                assert_eq!(outline.apart(&a, &b, 1e-5), told, "{x}");
                assert_eq!(outline.apart(&b, &a, 1e-5), told, "{x}");
            }
        }
    }
}

/// The walk over a coil asks before it works, and what ends the asking ends the walk.
#[test]
fn the_walk_asks_before_each_pair_of_outlines() {
    // a turn and a half of a helix of radius 10 and pitch 9, the bar upright beside it
    let pitch = 9.0;
    let step = core::f64::consts::TAU / 16.0;
    let at = |i: u32| {
        let (s, c) = fmath::sin_cos(step * f64::from(i));
        let on = Point3::new(10.0 * c, 10.0 * s, pitch / 16.0 * f64::from(i));
        let along = Vec3::new(-10.0 * s, 10.0 * c, pitch / core::f64::consts::TAU);
        (on, along * (4.0 / 3.0 * fmath::tan(0.25 * step)))
    };
    let (start, leaves) = at(0);
    let plane = Frame::new(start, -Vec3::Y, Vec3::X).unwrap();
    let normal = plane.z().as_vec();
    let way = leaves.normalized().unwrap();
    let outline = Outline::of(&bar(), &plane, (start, way), &mut free);
    let outline = outline.unwrap().unwrap();
    let mut path = Stretches::new();
    let mut frame = Rotation::IDENTITY;
    for i in 0..24 {
        let ((a, u), (b, v)) = (at(i), at(i + 1));
        let c = [a, a + u, b - v, b];
        let next = *carried(&c, frame).last().unwrap();
        path.span_framed(
            &c.map(|p| [p.x, p.y, p.z, 1.0]),
            (frame.apply(normal), next.apply(normal)),
            Some((frame, next)),
            0.1,
            [f64::from(i) / 24.0, f64::from(i + 1) / 24.0],
        )
        .unwrap();
        frame = next;
    }
    let sections = Sections {
        reach: 5.3,
        width: 5.3,
        off: 0.0,
        lean: normal.dot(way.as_vec()).abs(),
        spread: None,
    };
    let run = |outline: Option<&Outline>, limit: usize| {
        let mut used = 0;
        let r = path.clear_of_itself_on(&sections, 1e-5, outline, &mut |n| {
            used += n;
            if used > limit { Err(used) } else { Ok(()) }
        });
        (r, used)
    };
    assert!(run(None, usize::MAX).0.unwrap().is_err());
    let (r, whole) = run(Some(&outline), usize::MAX);
    assert_eq!(r, Ok(Ok(())));
    assert_eq!(run(Some(&outline), whole).0, Ok(Ok(())));
    for limit in [whole - 1, whole / 2, 0] {
        assert!(run(Some(&outline), limit).0.is_err(), "{limit}");
    }
    // a stop set part of the way through ends the walk at the next asking, and is no verdict
    for share in 1..8 {
        let stop = Stop::new();
        let (mut used, mut asked) = (0, 0);
        let r = path.clear_of_itself_on(&sections, 1e-5, Some(&outline), &mut |n| {
            asked += usize::from(stop.is_set());
            stop.check()?;
            used += n;
            if used > whole * share / 8 {
                stop.set();
            }
            Ok(())
        });
        assert_eq!((r, asked), (Err(Stopped), 1), "{share}");
    }
}

/// `(1e-4 t, 1e-5 t^2, 0)`, its frames turning with its tangent by `atan(0.2 t)` about Z.
fn short_bend() -> Stretch {
    let end = Rotation::about(UnitVec3::Z, fmath::atan2(0.2, 1.0));
    let lean = Vec3::new(1.0, 0.0, 0.01).normalized().unwrap().as_vec();
    let mut path = Stretches::new();
    path.span_framed(
        &[
            [0.0, 0.0, 0.0, 1.0],
            [5e-5, 0.0, 0.0, 1.0],
            [1e-4, 1e-5, 0.0, 1.0],
        ],
        (lean, end.apply(lean)),
        Some((Rotation::IDENTITY, end)),
        2000.0001,
        [0.0, 1.0],
    )
    .unwrap();
    path.list[0]
}

/// However short a piece is cut, its frame is the span's there: turned with the tangent, within
/// what its spin allows, or not given.
#[test]
fn a_piece_of_any_length_carries_the_turned_frame() {
    let whole = short_bend();
    let (mut read, mut long) = (0, 1.0);
    for deep in 1..50 {
        long *= 0.5;
        for from in [0.5, 1.0 - long] {
            let piece = whole.sub(from, from + long);
            let true_turn = Rotation::about(UnitVec3::Z, fmath::atan2(0.2 * from, 1.0));
            let normal = true_turn.apply(whole.normal);
            assert!(angle(piece.normal, normal) <= piece.turn, "{deep} {from}");
            if let Some(frame) = piece.frame {
                read += 1;
                let off = frame.angle_to(&true_turn);
                assert!(off <= piece.spin, "{deep} {from}: {off} {}", piece.spin);
            }
        }
    }
    assert!(read > 60, "{read}");
}

/// A short piece whose frame has turned by 11 degrees, and a straight stretch whose section shares
/// a point with one of the piece's: never told apart, in either order.
#[test]
fn a_short_turned_piece_is_not_told_apart_from_what_it_meets() {
    let sides: Vec<Segment> = {
        let c = [(-1e-4, -6e-6), (1e-4, -6e-6), (1e-4, 6e-6), (-1e-4, 6e-6)];
        let c = c.map(|(x, y)| Point2::new(x, y));
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect()
    };
    let plane = Frame::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.01), Vec3::Y).unwrap();
    let outline = Outline::of(&sides, &plane, (Point3::ORIGIN, UnitVec3::X), &mut free);
    let outline = outline.unwrap().unwrap();
    let whole = short_bend();
    for deep in 5..20 {
        let long = 1.0 / f64::from(1_u32 << deep);
        // a point of the section in the middle of the piece
        let t = 1.0 - 0.5 * long;
        let turned = Rotation::about(UnitVec3::Z, fmath::atan2(0.2 * t, 1.0));
        let q = Point3::new(1e-4 * t, 1e-5 * t * t, 0.0) + turned.apply(Vec3::Y * 9.5e-5);
        let run = [-2e-5, 2e-5].map(|z| Point3::new(q.x, 1e-4, z));
        let b = Carried {
            from: run[0],
            tangent: (Vec3::Z, 0.0),
            hull: &run,
            frame: Rotation::about(UnitVec3::Y, -core::f64::consts::FRAC_PI_2),
            turn: 0.0,
            spin: 0.0,
            long: 0.0,
            strays: 0.0,
        };
        let piece = whole.sub(1.0 - long, 1.0);
        let (hull, n) = piece.hull();
        if let Some(a) = piece.carried(&hull[..n]) {
            assert!(!outline.apart(&a, &b, 1e-5), "{deep}");
            assert!(!outline.apart(&b, &a, 1e-5), "{deep}");
        }
    }
}

/// A cubic whose middle side is short and points aside: near its middle that side alone lifts the
/// tangent, so the twist is never less than the area the tangents go round, however short it is.
#[test]
fn a_short_side_counts_in_the_twist() {
    // the area for `d` 8e-13, which it grows with: with X = (1-t)^2 + t^2, Y = 0.2 t^2,
    // Z = 1.6e-9 t (1-t) the integral of Z / |(X, Y, Z)| times 0.4 t (1-t) / (X^2 + Y^2)
    let steps = 2000;
    let area: f64 = (0..steps)
        .map(|i| {
            let t = (f64::from(i) + 0.5) / f64::from(steps);
            let s = 1.0 - t;
            let (x, y, z) = (s * s + t * t, 0.2 * t * t, 1.6e-9 * t * s);
            z / Vec3::new(x, y, z).length() * 0.4 * t * s / (x * x + y * y)
        })
        .sum::<f64>()
        / f64::from(steps);
    assert!((area - 1.23368e-10).abs() < 1e-14, "{area}");
    for times in [1e-6, 1e-3, 0.1, 1.0, 1.3, 2.0, 10.0, 1e3] {
        let d = 8e-13 * times;
        let mut h = [[0.0; 4]; MOST_CTRL];
        h[0] = [0.0, 0.0, 0.0, 1.0];
        h[1] = [1e-3, 0.0, 0.0, 1.0];
        h[2] = [1e-3, 0.0, d, 1.0];
        h[3] = [2e-3, 2e-4, d, 1.0];
        let bound = twist(3, &h, 0.8).unwrap();
        assert!(bound >= area * times, "{d}: {bound}");
    }
}

/// The least turn is read from directions, whatever the vectors' lengths; the identity is for two
/// that run one way, and two that run opposite ways have none.
#[test]
fn the_least_turn_shows_at_any_length() {
    let (a, b) = (Vec3::X, Vec3::new(1.0, 0.2, 0.0));
    let want = Rotation::about(UnitVec3::Z, fmath::atan2(0.2, 1.0));
    for long in [1.0, 1e-5, 1e-9, 1e-30, 1e-200, 1e100] {
        let (turn, off) = least((a * long, 0.0), (b * long, 0.0)).unwrap();
        assert!(turn.angle_to(&want) <= off && off < 1e-13, "{long:e}");
        let (turn, off) = least((a * long, 0.0), (a, 0.0)).unwrap();
        assert!(turn == Rotation::IDENTITY && off < 1e-13, "{long:e}");
        assert!(least((a * long, 0.0), (-a, 0.0)).is_none(), "{long:e}");
    }
    assert!(least((a, 0.01), (b, 0.0)).is_none());
    assert!(least((a, f64::NAN), (b, 0.0)).is_none());
    assert!(least((Vec3::ZERO, 0.0), (b, 0.0)).is_none());
}
