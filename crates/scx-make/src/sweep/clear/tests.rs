// Written for solidcorex. Apache-2.0.
//! "Outlines apart": its bound holds every section, and its answers don't turn on the order.

use scx_base::hash::Rng;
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
        if let Some(turn) = least(tangent(i), tangent(i + 1)) {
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
}
