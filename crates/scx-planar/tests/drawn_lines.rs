// Written for solidcorex. Apache-2.0.
//! Lines drawn on a region ([`Region::walks_along`]) and the region of an outline that runs out
//! along a line and back over it ([`outline_region`]; issue #1378).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{
    Degenerate, InnerLine, LineEnd, LinedStep, LinedWalks, LinesFault, LoopId, MAX_LINE_PAIRS,
    PlanarError, Region, Segment, SegmentRef, outline_region,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// [`Region::walks_along`] with nothing to end it.
trait Along {
    fn along(&self, lines: &[InnerLine]) -> Result<LinedWalks, LinesFault>;
}

impl Along for Region {
    fn along(&self, lines: &[InnerLine]) -> Result<LinedWalks, LinesFault> {
        self.walks_along(lines, &mut Budget::unlimited(), &Stop::new())
    }
}

fn points(of: &[(f64, f64)]) -> Vec<Point2> {
    of.iter().map(|&(x, y)| p(x, y)).collect()
}

fn read(
    outer: &[(f64, f64)],
    holes: &[&[(f64, f64)]],
) -> Result<(Region, Vec<InnerLine>), PlanarError> {
    let holes: Vec<_> = holes.iter().map(|h| points(h)).collect();
    outline_region(&points(outer), &holes, Resolution::default())
}

/// Each walk's points, one a step: where the step starts.
fn walked(region: &Region, lines: &[InnerLine], found: &LinedWalks) -> Vec<Vec<(f64, f64)>> {
    let start = |step: &LinedStep| match *step {
        LinedStep::Segment(r) => region.in_loop(r.in_loop).unwrap().segments()[r.segment].start(),
        LinedStep::Line { line, back } => lines[line].ends[usize::from(back)],
    };
    let end = |step: &LinedStep| match *step {
        LinedStep::Segment(r) => region.in_loop(r.in_loop).unwrap().segments()[r.segment].end(),
        LinedStep::Line { line, back } => lines[line].ends[usize::from(!back)],
    };
    for walk in &found.walks {
        for (a, b) in walk.iter().zip(walk.iter().cycle().skip(1)) {
            assert!(end(a).distance(start(b)) < 1e-5, "{a:?} {b:?}");
        }
    }
    let of = |w: &Vec<LinedStep>| w.iter().map(|s| (start(s).x, start(s).y)).collect();
    found.walks.iter().map(of).collect()
}

/// `walk` begun at the place `first`.
fn from(walk: &[(f64, f64)], first: (f64, f64)) -> Vec<(f64, f64)> {
    let i = walk.iter().position(|&q| q == first).unwrap();
    [&walk[i..], &walk[..i]].concat()
}

/// A 100 by 60 plate whose notch from the side x = 0 to x = 50 is closed onto the line y = 30, its
/// end a side of no length, or already one corner.
#[test]
fn a_closed_notch_is_a_line_from_the_side() {
    let whole = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 30.),
        (0., 30.),
    ];
    let mut one = whole.to_vec();
    one.remove(6);
    for outline in [whole.to_vec(), one] {
        for turn in 0..outline.len() {
            for back in [false, true] {
                let mut outline = outline.clone();
                outline.rotate_left(turn);
                if back {
                    outline.reverse();
                }
                let (region, lines) = read(&outline, &[]).unwrap();
                assert_eq!(region.area(), 6000.);
                assert_eq!(region.outer().segments().len(), 5);
                let found = region.along(&lines).unwrap();
                assert_eq!((found.walks.len(), found.places.len()), (1, 1));
                let walk = walked(&region, &lines, &found);
                assert_eq!(
                    from(&walk[0], (0., 60.)),
                    [
                        (0., 60.),
                        (0., 30.),
                        (50., 30.),
                        (0., 30.),
                        (0., 0.),
                        (100., 0.),
                        (100., 60.)
                    ],
                    "{turn} {back}"
                );
            }
        }
    }
}

/// A notch with a bend in it, one whose mouth is slanted, so that one side is longer, and a notch
/// at a corner of the plate.
#[test]
fn a_bent_notch_and_a_slanted_mouth_are_lines_too() {
    // in along y = 30 to x = 50, then up to y = 45
    let bent = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 45.),
        (50., 45.),
        (50., 30.),
        (0., 30.),
    ];
    let (region, lines) = read(&bent, &[]).unwrap();
    assert_eq!((region.area(), lines.len()), (6000., 2));
    let found = region.along(&lines).unwrap();
    let walk = walked(&region, &lines, &found);
    assert_eq!(walk.len(), 1);
    assert_eq!(
        from(&walk[0], (0., 60.))[1..6],
        [(0., 30.), (50., 30.), (50., 45.), (50., 30.), (0., 30.)]
    );
    // the side under the notch stands 10 farther in than the one above it
    let step = [
        (10., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 30.),
        (10., 30.),
    ];
    let (region, lines) = read(&step, &[]).unwrap();
    assert_eq!((region.area(), lines.len()), (5700., 1));
    assert_eq!(region.outer().segments().len(), 6);
    let ends = lines[0].ends;
    assert_eq!(ends.map(|e| (e.x, e.y)), [(10., 30.), (50., 30.)]);
    region.along(&lines).unwrap();
}

/// A hole closed whole onto one line is no hole: the line stands inside, a walk of its own. One
/// closed at its end keeps the rest.
#[test]
fn a_hole_closed_onto_a_line_is_that_line() {
    let plate = [(0., 0.), (100., 0.), (100., 60.), (0., 60.)];
    let shut = [(20., 30.), (20., 30.), (50., 30.), (50., 30.)];
    let (region, lines) = read(&plate, &[&shut]).unwrap();
    assert!(region.holes().is_empty());
    assert_eq!((lines.len(), lines[0].on_loop), (1, [false; 2]));
    let found = region.along(&lines).unwrap();
    assert_eq!(found.walks.len(), 2);
    assert_eq!(found.places.len(), 2);
    assert!(matches!(found.walks[0][0], LinedStep::Segment(r) if r.in_loop == LoopId::Outer));
    assert_eq!(found.walks[1].len(), 2);

    let slot = [
        (20., 20.),
        (30., 20.),
        (30., 30.),
        (50., 30.),
        (50., 30.),
        (30., 30.),
        (30., 40.),
        (20., 40.),
    ];
    let (region, lines) = read(&plate, &[&shut.map(|(x, _)| (x, 50.)), &slot]).unwrap();
    assert_eq!((region.holes().len(), lines.len()), (1, 2));
    assert_eq!(region.area(), 5800.);
    let found = region.along(&lines).unwrap();
    // the outer loop, the hole with its line, and the line alone
    assert_eq!(
        found.walks.iter().map(Vec::len).collect::<Vec<_>>(),
        [4, 7, 2]
    );
}

/// An outline with no such line is [`Region::new`]'s, its refusals too, by the corners given.
#[test]
fn what_is_no_closed_notch_is_read_as_before() {
    let open = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 31.),
        (50., 31.),
        (50., 29.),
        (0., 29.),
    ];
    let (region, lines) = read(&open, &[]).unwrap();
    assert_eq!((region.area(), lines.len()), (5900., 0));
    // a short side beside no such line
    let short = [(0., 0.), (100., 0.), (100., 0.), (100., 60.), (0., 60.)];
    let at = SegmentRef {
        in_loop: LoopId::Outer,
        segment: 1,
    };
    assert_eq!(
        read(&short, &[]).unwrap_err(),
        PlanarError::Degenerate {
            at,
            why: Degenerate::Short
        }
    );
    // a side that runs over another, but not from a tip: the outline crosses itself there
    let eight = [(0., 0.), (10., 10.), (10., 0.), (0., 10.)];
    assert!(matches!(
        read(&eight, &[]),
        Err(PlanarError::Crossing { .. })
    ));
    // out and back, and nothing else
    assert!(read(&[(0., 0.), (10., 0.), (10., 0.)], &[]).is_err());
    assert!(read(&[(0., 0.), (f64::NAN, 0.), (10., 0.)], &[]).is_err());
    // a closed notch, and two sides that cross beside it: named by the corners given
    let both = [
        (0., 0.),
        (0., 30.),
        (20., 30.),
        (0., 30.),
        (0., 60.),
        (60., 0.),
        (60., 60.),
    ];
    let named = |k| SegmentRef {
        in_loop: LoopId::Outer,
        segment: k,
    };
    assert_eq!(
        read(&both, &[]).unwrap_err(),
        PlanarError::Crossing {
            a: named(4),
            b: named(6)
        }
    );
}

/// Lines from a corner, taken in turn; from the outer loop to a hole, which are one walk then; at
/// a star inside; and on a region with round sides.
#[test]
fn the_walk_keeps_the_region_on_its_left() {
    let line = |a: (f64, f64), b: (f64, f64), names: [u32; 2], on_loop: [bool; 2]| InnerLine {
        ends: [p(a.0, a.1), p(b.0, b.1)],
        names,
        on_loop,
        spread: 0.0,
    };
    let plate = [(0., 0.), (10., 0.), (10., 10.), (0., 10.)];
    let (square, _) = read(&plate, &[]).unwrap();
    let low = line((0., 0.), (5., 1.), [0, 1], [true, false]);
    let high = line((1., 5.), (0., 0.), [2, 0], [false, true]);
    let on = line((5., 1.), (8., 5.), [1, 3], [false; 2]);
    for lines in [
        vec![low, high, on],
        vec![on, high, low],
        vec![high, on, low],
    ] {
        let found = square.along(&lines).unwrap();
        let walk = walked(&square, &lines, &found);
        assert_eq!(walk.len(), 1);
        // round the corner clockwise: the high one first, coming down the side x = 0
        assert_eq!(
            from(&walk[0], (0., 10.)),
            [
                (0., 10.),
                (0., 0.),
                (1., 5.),
                (0., 0.),
                (5., 1.),
                (8., 5.),
                (5., 1.),
                (0., 0.),
                (10., 0.),
                (10., 10.)
            ]
        );
    }

    let hole = [(4., 4.), (4., 6.), (6., 6.), (6., 4.)];
    let (ring, _) = read(&plate, &[&hole]).unwrap();
    let bridge = line((0., 0.), (4., 4.), [0, 1], [true; 2]);
    let found = ring.along(&[bridge]).unwrap();
    assert_eq!(walked(&ring, &[bridge], &found)[0].len(), 10);
    assert_eq!(found.walks.len(), 1);
    assert!(found.ends[0].iter().all(|e| matches!(e, LineEnd::Joint(_))));
    // a second one cuts the ring in two, as a line across the square does
    let second = line((10., 10.), (6., 6.), [2, 3], [true; 2]);
    assert_eq!(
        ring.along(&[bridge, second]),
        Err(LinesFault::Cut { line: 1 })
    );
    let across = line((0., 0.), (10., 10.), [0, 1], [true; 2]);
    assert_eq!(square.along(&[across]), Err(LinesFault::Cut { line: 0 }));
    let out = line((0., 0.), (12., 5.), [0, 1], [true, false]);
    assert_eq!(square.along(&[out]), Err(LinesFault::NotHeld));

    let arms = [(8., 5.), (5., 8.), (2., 5.), (5., 2.)];
    let star: Vec<_> = (0..4)
        .map(|i| line((5., 5.), arms[i], [0, 1 + i as u32], [false; 2]))
        .collect();
    let found = square.along(&star).unwrap();
    let walk = walked(&square, &star, &found);
    assert_eq!(walk.len(), 2);
    let tips: Vec<_> = from(&walk[1], (8., 5.))
        .into_iter()
        .filter(|q| *q != (5., 5.))
        .collect();
    // about a tree the region lies outside: clockwise
    assert_eq!(tips, [(8., 5.), (5., 2.), (2., 5.), (5., 8.)]);

    // a disc, with a line from its seam to the middle
    let disc = Segment::circle(p(0., 0.), 5., scx_planar::Sense::Forward);
    let seam = disc.start();
    let disc = Region::new(vec![disc], vec![], Resolution::default()).unwrap();
    let spoke = line((seam.x, seam.y), (0., 0.), [0, 1], [true, false]);
    let found = disc.along(&[spoke]).unwrap();
    assert_eq!(found.walks.iter().map(Vec::len).collect::<Vec<_>>(), [3]);
}

/// The outline from every corner and both ways round.
fn every_way(outline: &[(f64, f64)]) -> Vec<Vec<(f64, f64)>> {
    let mut all = Vec::new();
    for turn in 0..outline.len() {
        let mut one = outline.to_vec();
        one.rotate_left(turn);
        all.push(one.clone());
        one.reverse();
        all.push(one);
    }
    all
}

/// The resolution is 1e-5. A notch narrower than that all along is a line. One as wide as that at
/// its mouth, at its end or all along, or wider, is not taken out: it is refused as given or, where
/// [`Region::new`] takes it, kept with its area.
#[test]
fn only_what_is_thinner_than_the_resolution_is_taken_out() {
    let notch = |mouth: f64, end: f64| {
        [
            (0., 0.),
            (100., 0.),
            (100., 60.),
            (0., 60.),
            (0., 30. + mouth),
            (50., 30. + end),
            (50., 30.),
            (0., 30.),
        ]
    };
    for (mouth, end, thin) in [
        (0., 0., true),
        (9.9e-6, 9.9e-6, true),
        (9.9e-6, 0., true),
        (0., 9.9e-6, true),
        (1e-5, 1e-5, false),
        (1e-5, 0., false),
        (0., 1e-5, false),
        (1.01e-5, 0., false),
        (0., 1.01e-5, false),
        (1.9e-5, 0., false),
        (5e-5, 0., false),
        (1.01e-5, 1.01e-5, false),
        (3e-5, 3e-5, false),
    ] {
        for outline in every_way(&notch(mouth, end)) {
            let what = format!("{mouth:e} {end:e} {outline:?}");
            let got = read(&outline, &[]);
            if thin {
                let (region, lines) = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(lines.len(), 1, "{what}");
                assert!((region.area() - 6000.).abs() < 1e-5 * 60., "{what}");
                region.along(&lines).unwrap();
            } else if let Ok((region, lines)) = got {
                assert!(lines.is_empty(), "{what}");
                let open = 6000. - 25. * (mouth + end);
                assert!((region.area() - open).abs() < 1e-9, "{what}");
            }
        }
    }
}

/// The same beside a side whose far end is at 2^24, where a distance kept as a float from that end
/// loses the last part in 1500 of the resolution: a corner 1.0001 of it from that side read as nearer.
/// Another slit, which has the outline refused as it was given, changes nothing.
#[test]
fn a_width_beside_a_far_corner_is_measured_to_its_last_digits() {
    let far = 16_777_216.0;
    for (part, thin) in [(0.8, true), (1.0001, false), (1.001, false)] {
        let d = part * 1e-5 / core::f64::consts::SQRT_2;
        let wedge = [
            (0., 0.),
            (far, far),
            (-1. - d, -1. + d),
            (-11., 9.),
            (far, far + 20.),
            (far + 25., far - 5.),
            (10., -10.),
        ];
        let slit = [(5., -5.), (6., -4.), (5., -5.)];
        for (outline, other) in [(wedge.to_vec(), 0), ([&wedge[..], &slit].concat(), 1)] {
            for outline in every_way(&outline) {
                let what = format!("{part}: {outline:?}");
                let (_, lines) = read(&outline, &[]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                assert_eq!(lines.len(), other + usize::from(thin), "{what}");
            }
        }
    }
}

/// A slit that widens from nothing, or from 0.9 of the resolution, to 1.9 of it, with a corner on one
/// of its sides alone: that corner lies nearer to the straight line from the tip to the far end than
/// to the side across from it. Its narrow part may be a line. Its mouth stays open, both corners of
/// it, or the whole is refused.
#[test]
fn a_slit_that_widens_past_the_resolution_is_not_taken_out() {
    let widening = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30. + 1.9e-5),
        (50., 30. + 9e-6),
        (50., 30.),
        (25., 30.),
        (0., 30.),
    ];
    let wedge = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30. + 1.9e-5),
        (50., 30.),
        (25., 30.),
        (0., 30.),
    ];
    for outline in every_way(&widening).into_iter().chain(every_way(&wedge)) {
        if let Ok((region, _)) = read(&outline, &[]) {
            let corners = region.outer().segments().iter().map(Segment::start);
            let mouth = corners.filter(|c| c.x == 0. && (c.y - 30.).abs() < 1e-4);
            assert_eq!(mouth.count(), 2, "{outline:?}");
        }
    }
}

/// Notches that meet: three arms from one place inside, reached from the side by a fourth. The
/// same lines whichever corner is first and whichever way round.
#[test]
fn arms_that_meet_inside_are_each_a_line() {
    let arms = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (50., 50.),
        (50., 30.),
        (80., 30.),
        (50., 30.),
        (50., 10.),
        (50., 30.),
        (0., 30.),
    ];
    for outline in every_way(&arms) {
        let (region, lines) = read(&outline, &[]).unwrap();
        assert_eq!((region.area(), lines.len()), (6000., 4), "{outline:?}");
        let mut tips: Vec<(i32, i32)> = lines
            .iter()
            .flat_map(|l| l.ends)
            .map(|e| (e.x as i32, e.y as i32))
            .filter(|e| *e != (50, 30))
            .collect();
        tips.sort_unstable();
        assert_eq!(tips, [(0, 30), (50, 10), (50, 50), (80, 30)]);
        for turn in 0..lines.len() {
            let mut lines = lines.clone();
            lines.rotate_left(turn);
            let found = region.along(&lines).unwrap();
            assert_eq!((found.walks.len(), found.walks[0].len()), (1, 5 + 8));
            walked(&region, &lines, &found);
        }
    }
}

/// A long bent slit is read in one pass, and so are many beside each other; more lines than are held
/// against one another are refused by name.
#[test]
fn many_corners_and_many_lines() {
    let n = 20_000;
    let up = |i: usize| (50. + (i % 2) as f64, 1. + i as f64 * 1e-2);
    let mut outline = vec![
        (50., 0.),
        (100., 0.),
        (100., 300.),
        (0., 300.),
        (0., 0.),
        (50., 0.),
    ];
    outline.extend((0..n).map(up));
    outline.extend((0..n - 1).rev().map(up));
    let (region, lines) = read(&outline, &[]).unwrap();
    assert_eq!((region.area(), lines.len()), (30_000., n));
    let pairs = n * (region.outer().segments().len() + n);
    assert!(pairs > MAX_LINE_PAIRS);
    assert_eq!(region.along(&lines), Err(LinesFault::TooMany { pairs }));

    let mut comb = vec![(0., 10.), (0., 0.)];
    for i in 1..=600 {
        let x = f64::from(i);
        comb.extend([(x, 0.), (x, 5.), (x, 0.)]);
    }
    comb.extend([(601., 0.), (601., 10.)]);
    let (region, lines) = read(&comb, &[]).unwrap();
    assert_eq!((region.area(), lines.len()), (6010., 600));
    let found = region.along(&lines).unwrap();
    assert_eq!((found.walks.len(), found.walks[0].len()), (1, 604 + 1200));
}

/// The work is that of the pairs: many ends of one name are put together once, and what is found is
/// used again. It is paid for, so a short budget ends it and a set stop does, also where the lines
/// would be refused for a ring.
#[test]
fn many_lines_with_one_name_cost_their_pairs() {
    let square = points(&[(0., 0.), (10., 0.), (10., 10.), (0., 10.)]);
    let (square, _) = outline_region(&square, &[], Resolution::default()).unwrap();
    let copies = |n: usize, names: [u32; 2]| {
        let ends = [p(2., 2.), p(3., 3.)];
        let one = InnerLine {
            ends,
            names,
            on_loop: [false; 2],
            spread: 0.,
        };
        vec![one; n]
    };
    let run = |lines: &[InnerLine], grant: u64| {
        let mut budget = Budget::new(grant);
        let found = square.walks_along(lines, &mut budget, &Stop::new());
        (found, budget.used())
    };
    for names in [[7, 7], [7, 8]] {
        let n = 256;
        let (found, cost) = run(&copies(n, names), u64::MAX);
        assert_eq!(found, Err(LinesFault::Cut { line: 1 }));
        // each pair once, and the ends of a name against each other in units of 64
        let pairs = (n * 4 + n * (n - 1) / 2) as u64;
        assert!(pairs <= cost && cost <= pairs + pairs / 4, "{cost} {pairs}");
        for grant in [0, 1, 1000, cost - 1] {
            let (found, _) = run(&copies(n, names), grant);
            assert!(matches!(found, Err(LinesFault::Exhausted(_))), "{found:?}");
        }
        assert_eq!(run(&copies(n, names), cost).0, found);
    }
    // the most lines that are taken on four sides, and one more
    let (most, _) = run(&copies(1022, [7, 7]), 100);
    assert!(matches!(most, Err(LinesFault::Exhausted(_))), "{most:?}");
    let pairs = 1023 * (4 + 1023);
    let (more, _) = run(&copies(1023, [7, 7]), 100);
    assert_eq!(more, Err(LinesFault::TooMany { pairs }));

    let stop = Stop::new();
    stop.set();
    let found = square.walks_along(&copies(2, [7, 7]), &mut Budget::unlimited(), &stop);
    assert!(matches!(found, Err(LinesFault::Stopped(_))));
}

/// A hole of one place, or no longer than the resolution, is refused as [`Region::new`] refuses it,
/// also where another loop has a line: nothing would be left to show it.
#[test]
fn a_hole_of_one_place_is_refused() {
    let plate = [(0., 0.), (100., 0.), (100., 60.), (0., 60.)];
    let shut: &[(f64, f64)] = &[(20., 30.), (50., 30.), (50., 30.), (20., 30.)];
    for hole in [
        &[(70., 30.)][..],
        &[(70., 30.), (70., 30.)],
        &[(70., 30.), (70., 30.), (70., 30.)],
        &[(70., 30.), (70. + 5e-6, 30.), (70., 30. + 5e-6)],
        &[],
    ] {
        assert!(read(&plate, &[hole]).is_err());
        assert!(read(&plate, &[shut, hole]).is_err(), "{hole:?}");
    }
}

/// Where the boundary touches itself: a hole with a corner on the plate's side, and one that
/// touches that hole in turn, all one walk. A line from the pinch goes with the part of the region
/// it runs into, above the hole or below, and a line from walk to walk joins them.
#[test]
fn a_line_at_a_pinch_goes_with_the_part_it_runs_into() {
    let line = |a: (f64, f64), b: (f64, f64), names: [u32; 2], on_loop: [bool; 2]| InnerLine {
        ends: [p(a.0, a.1), p(b.0, b.1)],
        names,
        on_loop,
        spread: 0.0,
    };
    let sides = |c: &[(f64, f64)]| -> Vec<Segment> {
        let next = c.iter().cycle().skip(1);
        let side = |(a, b): (&(f64, f64), &(f64, f64))| Segment::line(p(a.0, a.1), p(b.0, b.1));
        c.iter().zip(next).map(side).collect()
    };
    let plate = [(0., 0.), (100., 0.), (100., 60.), (0., 60.), (0., 30.)];
    let hole = [(0., 30.), (20., 40.), (20., 20.)];
    let next = [(20., 40.), (30., 50.), (30., 40.)];
    let far = [(60., 30.), (70., 40.), (70., 20.)];
    for turn in 0..3 {
        let mut hole = hole;
        hole.rotate_left(turn);
        let holes = vec![sides(&hole), sides(&next), sides(&far)];
        let region = Region::with_pinches(sides(&plate), holes, Resolution::default()).unwrap();
        assert_eq!((region.walks().len(), region.pinches().len()), (2, 2));
        // no line at all: the region's own walks
        let found = region.along(&[]).unwrap();
        let own: Vec<Vec<_>> = region.walks();
        let own: Vec<Vec<_>> = own
            .iter()
            .map(|w| w.iter().map(|r| LinedStep::Segment(*r)).collect())
            .collect();
        assert_eq!(found.walks, own);

        let above = line((0., 30.), (5., 50.), [0, 1], [true, false]);
        let below = line((5., 10.), (0., 30.), [2, 0], [false, true]);
        let around = [
            (0., 60.),
            (0., 30.),
            (20., 40.),
            (30., 50.),
            (30., 40.),
            (20., 40.),
            (20., 20.),
            (0., 30.),
            (0., 0.),
            (100., 0.),
            (100., 60.),
        ];
        let with = |up: bool, down: bool| {
            let mut all = around.to_vec();
            if down {
                all.splice(8..8, [(5., 10.), (0., 30.)]);
            }
            if up {
                all.splice(2..2, [(5., 50.), (0., 30.)]);
            }
            all
        };
        for (lines, up, down) in [
            (vec![above], true, false),
            (vec![below], false, true),
            (vec![above, below], true, true),
            (vec![below, above], true, true),
        ] {
            let found = region.along(&lines).unwrap();
            assert_eq!(found.walks.len(), 2);
            let walk = walked(&region, &lines, &found);
            assert_eq!(from(&walk[0], (0., 60.)), with(up, down), "{turn}");
        }

        // from the pinch to the hole that stands alone, which is on the walk then
        let join = line((20., 20.), (60., 30.), [3, 4], [true; 2]);
        let found = region.along(&[join]).unwrap();
        assert_eq!((found.walks.len(), found.walks[0].len()), (1, 11 + 3 + 2));
        walked(&region, &[join], &found);
        // the plate and the holes that touch it are one walk: a line between them cuts the region
        for cut in [
            line((20., 20.), (0., 0.), [3, 4], [true; 2]),
            line((30., 50.), (100., 60.), [3, 4], [true; 2]),
        ] {
            assert_eq!(
                region.along(&[cut]),
                Err(LinesFault::Cut { line: 0 }),
                "{turn}"
            );
        }
    }
}

/// A hole of no corner or of one, or of corners all at one place, is refused beside a closed notch
/// as it is without one, and named by its place among the holes given, whichever were closed whole.
#[test]
fn a_hole_too_short_is_refused_beside_a_closed_notch_too() {
    let plate = [(0., 0.), (100., 0.), (100., 60.), (0., 60.)];
    let notched = [
        (0., 0.),
        (100., 0.),
        (100., 60.),
        (0., 60.),
        (0., 30.),
        (50., 30.),
        (0., 30.),
    ];
    let shut: &[(f64, f64)] = &[(60., 10.), (90., 10.), (90., 10.)];
    let hole: &[(f64, f64)] = &[(60., 40.), (60., 50.), (70., 50.)];
    let one = (80., 40.);
    for short in [&[][..], &[one], &[one; 2], &[one; 3]] {
        let alone = read(&plate, &[hole, short]).unwrap_err();
        assert_eq!(read(&notched, &[hole, short]).unwrap_err(), alone);
        if short.is_empty() {
            let in_loop = LoopId::Hole(1);
            assert_eq!(alone, PlanarError::Empty { in_loop });
        }
        // after a hole that is closed whole
        assert_eq!(read(&notched, &[shut, short]).unwrap_err(), alone);
        assert_eq!(read(&plate, &[shut, short]).unwrap_err(), alone);
    }
    assert_eq!(read(&notched, &[shut, hole]).unwrap().1.len(), 2);
}
