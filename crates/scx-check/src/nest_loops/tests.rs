// Written for solidcorex. Apache-2.0.
//! Compare face test 37 with its original full scan, including invalid arrangements.

use core::f64::consts::TAU;

use scx_brep::{EdgeId, EdgeUse, ShellId};
use scx_curve::{Circle2, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_surface::{Cylinder, Plane, Surface};

use super::*;

fn face(surface: Surface, loops: Vec<LoopRecord>) -> FaceRecord {
    FaceRecord::new(surface, [ShellId::from_raw(0); 2], loops)
}

fn plane(loops: Vec<LoopRecord>) -> FaceRecord {
    face(Surface::Plane(Plane::new(Frame::WORLD)), loops)
}

/// Clockwise, with the sample at the middle of the left edge.
fn hole(x: f64, y: f64, r: f64) -> LoopRecord {
    let points = [
        Point2::new(x - r, y - r),
        Point2::new(x - r, y + r),
        Point2::new(x + r, y + r),
        Point2::new(x + r, y - r),
    ];
    let edges = points.iter().zip(points.iter().cycle().skip(1));
    LoopRecord::new(
        edges
            .map(|(&a, &b)| {
                EdgeUse::new(
                    EdgeId::from_raw(0),
                    Sense::Forward,
                    UseGeom::Pcurve {
                        curve: Curve2::Line(Line2::through(a, b).unwrap()),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                )
            })
            .collect(),
    )
}

fn circle(r: f64, sense: Sense) -> LoopRecord {
    let c = Circle2::new(Frame2::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
    LoopRecord::new(vec![EdgeUse::new(
        EdgeId::from_raw(0),
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Circle(c),
            interval: Extent1d::new(0.0, TAU).unwrap(),
        },
    )])
}

/// Reference independent of both the boxes and the candidate order.
fn scan(rec: &FaceRecord) -> Vec<Failed> {
    let all: Vec<_> = rec.loops.iter().map(|lp| Alone::of(rec, lp)).collect();
    let holds = |a: &Alone, p| a.holds::<()>(p, &mut |_| Ok(())).unwrap();
    let outer = all.first().filter(|a| a.ccw == Some(true));
    let first = usize::from(outer.is_some());
    let mut out = Vec::new();
    for (inner, lp) in rec.loops.iter().enumerate().skip(first) {
        let Some(p) = sample(lp) else { continue };
        if let Some(side @ (UvSide::Outside | UvSide::Near)) = outer.and_then(|o| holds(o, p)) {
            out.push(Failed {
                inner,
                within: None,
                side,
            });
        } else if let Some((j, _)) = all
            .iter()
            .enumerate()
            .skip(first)
            .find(|&(j, a)| j != inner && holds(a, p) == Some(UvSide::Inside))
        {
            out.push(Failed {
                inner,
                within: Some(j),
                side: UvSide::Inside,
            });
        }
    }
    out
}

/// [`scan`] of the questions about a loop of `fresh` alone.
fn scan_since(rec: &FaceRecord, fresh: &[bool]) -> Vec<Failed> {
    let all: Vec<_> = rec.loops.iter().map(|lp| Alone::of(rec, lp)).collect();
    let holds = |a: &Alone, p| a.holds::<()>(p, &mut |_| Ok(())).unwrap();
    let outer = all.first().filter(|a| a.ccw == Some(true));
    let first = usize::from(outer.is_some());
    let mut out = Vec::new();
    for (inner, lp) in rec.loops.iter().enumerate().skip(first) {
        let Some(p) = sample(lp) else { continue };
        let asked = |j: usize| j != inner && (fresh[inner] || fresh[j]);
        let side = outer.filter(|_| asked(0)).and_then(|o| holds(o, p));
        let failed = match side {
            Some(side @ (UvSide::Outside | UvSide::Near)) => Some((None, side)),
            _ => (first..all.len())
                .find(|&j| asked(j) && holds(&all[j], p) == Some(UvSide::Inside))
                .map(|j| (Some(j), UvSide::Inside)),
        };
        out.extend(failed.map(|(within, side)| Failed {
            inner,
            within,
            side,
        }));
    }
    out
}

/// [`unnested_since`] against the scan, for each loop changed alone, each two, all and none, with the boxes
/// kept with the face and without.
fn compare_since(rec: &FaceRecord) {
    let n = rec.loops.len();
    let mut sets = vec![vec![false; n], vec![true; n]];
    let some = |on: [usize; 2]| (0..n).map(|k| on.contains(&k)).collect::<Vec<_>>();
    // of a long list, its ends and some between
    let few: Vec<usize> = (0..n)
        .filter(|k| n <= 12 || k % (n / 6) == 0 || k + 1 == n)
        .collect();
    sets.extend(
        few.iter()
            .flat_map(|&i| few.iter().map(move |&j| some([i, j]))),
    );
    let cold = FaceRecord::new(rec.surface.clone(), rec.sides, rec.loops.clone());
    let warm = cold.clone();
    let _ = warm.is_bounded_region();
    for fresh in &sets {
        let expected = scan_since(rec, fresh);
        for rec in [&cold, &warm] {
            let found = unnested_since(rec, fresh, |_| Ok::<_, ()>(())).unwrap();
            assert_eq!(found, expected, "{fresh:?}");
        }
    }
    assert_eq!(scan_since(rec, &vec![true; n]), scan(rec));
}

fn compare(rec: &FaceRecord, expected: &[(usize, Option<usize>)]) -> u64 {
    compare_since(rec);
    let mut budget = Budget::new(u64::MAX);
    let found = unnested(rec, |n| budget.charge(n)).unwrap();
    assert_eq!(found, scan(rec));
    let read = unnested_paid(rec, PaidAlone::of, |_| Ok::<_, ()>(()), |_| {});
    assert_eq!(read.unwrap(), found, "read as it is paid for");
    let pairs: Vec<_> = found.iter().map(|f| (f.inner, f.within)).collect();
    assert_eq!(pairs, expected);
    budget.used()
}

/// The containments alone charged, and the hits of each search of the index told.
fn unnested_with<E>(
    rec: &FaceRecord,
    mut charge: impl FnMut(u64) -> Result<(), E>,
    queried: impl FnMut(usize),
) -> Result<Vec<Failed>, E> {
    let asked = |work| match work {
        Work::Ask => charge(1),
        Work::Look(_) | Work::Read(_) => Ok(()),
    };
    unnested_paid(rec, whole, asked, queried)
}

#[test]
fn a_winding_box_includes_curve_extrema_in_either_direction() {
    for sense in [Sense::Forward, Sense::Reversed] {
        let rec = plane(vec![circle(5.0, sense)]);
        let bounds = rec.winding_box().unwrap();
        for (x, y) in [(5.0, 0.0), (-5.0, 0.0), (0.0, 5.0), (0.0, -5.0)] {
            assert!(bounds.contains_point(Point2::new(x, y), 0.0));
        }
        assert_eq!(rec.containment_box().is_some(), sense == Sense::Forward);
    }
}

#[test]
fn nested_holes_name_the_first_container_even_two_levels_down() {
    let mut loops = vec![
        circle(100.0, Sense::Forward),
        circle(5.0, Sense::Reversed),
        hole(0.0, 0.0, 3.0),
        hole(0.0, 0.0, 1.0),
        // Inside the circle, far from the chord of its single use.
        hole(0.0, 4.0, 0.25),
    ];
    loops.extend((0..24).map(|i| hole(10.0 + 3.0 * f64::from(i), 0.0, 0.5)));
    let rec = plane(loops);
    // One outer query per hole. Each of the three failures stops at loop 1.
    assert_eq!(
        compare(&rec, &[(2, Some(1)), (3, Some(1)), (4, Some(1))]),
        28 + 3
    );
}

#[test]
fn the_first_box_hit_need_not_be_the_first_container() {
    // Both samples (3.5, 4) and (4, 4) are in the circle's box but outside the circle.
    // The second lies in the first square. It takes two queries to tell.
    let rec = plane(vec![
        circle(5.0, Sense::Reversed),
        hole(4.5, 4.0, 1.0),
        hole(4.25, 4.0, 0.25),
    ]);
    assert_eq!(compare(&rec, &[(2, Some(1))]), 3);
    // An outline listed after a hole is still a candidate in a malformed record.
    let reversed = plane(vec![hole(0.0, 0.0, 1.0), circle(5.0, Sense::Forward)]);
    assert_eq!(compare(&reversed, &[(0, Some(1))]), 1);
}

#[test]
fn crossing_holes_and_samples_on_another_loop() {
    let pair = |x| plane(vec![hole(0.0, 0.0, 2.0), hole(x, 0.0, 1.0)]);
    compare(&pair(2.5), &[(1, Some(0))]);
    // The sample (2, 0) touches the first box. It must reach the exact test, which says Near.
    assert_eq!(compare(&pair(3.0), &[]), 1);
    // Near the outer loop is a finding, and ends the search for that sample.
    let rec = plane(vec![
        circle(5.0, Sense::Forward),
        hole(6.0, 0.0, 1.0),
        hole(9.0, 0.0, 0.5),
    ]);
    assert_eq!(compare(&rec, &[(1, None), (2, None)]), 2);
    let sides: Vec<_> = scan(&rec).into_iter().map(|f| f.side).collect();
    assert_eq!(sides, [UvSide::Near, UvSide::Outside]);
}

#[test]
fn a_periodic_lift_can_be_inside_a_distant_box() {
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let rec = face(
        Surface::Cylinder(cylinder),
        vec![hole(0.0, 0.0, 1.0), hole(TAU, 0.0, 0.25)],
    );
    // the small hole holds no lift of the large one's sample, so it is not asked
    assert_eq!(compare(&rec, &[(1, Some(0))]), 1);
}

/// Holes about a cylinder, each written any number of turns off, small ones within large ones
/// among them: what every loop asked in turn finds, and holes apart ask no other.
#[test]
fn holes_written_turns_apart_are_found_by_their_lifts() {
    let cylinder = Cylinder::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let on = |loops| face(Surface::Cylinder(cylinder), loops);
    let (mut apart, mut nested, mut expected) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..40_i32 {
        let (u, v) = (f64::from(k % 8) * TAU / 8.0, f64::from(k / 8));
        let off = |by: i32| u + TAU * f64::from(by % 5 - 2);
        apart.push(hole(off(k), v, 0.3));
        nested.push(hole(off(k), v, 0.3));
        if k % 3 == 0 {
            expected.push((nested.len(), Some(nested.len() - 1)));
            nested.push(hole(off(3 * k + 1), v, 0.1));
        }
    }
    compare(&on(nested), &expected);
    assert_eq!(compare(&on(apart), &[]), 0);
}

#[test]
fn a_sample_outside_the_surface_domain_still_asks_the_clockwise_loop() {
    let window = Extent2d::from_bounds(0.0, 0.0, 10.0, 10.0).unwrap();
    let net = Plane::new(Frame::WORLD).to_nurbs(&window).unwrap();
    let rec = face(
        Surface::Nurbs(net.into()),
        vec![hole(5.0, 5.0, 1.0), hole(-2.0, 5.0, 1.0)],
    );
    assert_eq!(compare(&rec, &[(1, Some(0))]), 1);
}

#[test]
fn a_missing_hull_keeps_the_scan_but_a_missing_sample_costs_nothing() {
    let rec = plane(vec![
        hole(0.0, 0.0, 1.0),
        LoopRecord::new(vec![]),
        hole(5.0, 0.0, 1.0),
    ]);
    assert_eq!(compare(&rec, &[]), 4);
}

#[test]
fn largest_first_does_not_collect_all_concentric_overlaps() {
    let rec = plane(
        (1..=512)
            .rev()
            .map(|r| hole(0.0, 0.0, f64::from(r)))
            .collect(),
    );
    let mut budget = Budget::new(511);
    let mut hits = Vec::new();
    let found = unnested_with(&rec, |n| budget.charge(n), |n| hits.push(n)).unwrap();
    assert_eq!(found, scan(&rec));
    assert_eq!(found.len(), 511);
    for (i, failure) in found.iter().enumerate() {
        assert_eq!((failure.inner, failure.within), (i + 1, Some(0)));
    }
    // Only the largest square needs the tree, and its sample misses every smaller box.
    // Eager collection over all 512 boxes would give 131,328 hits, even on this budget.
    assert_eq!(hits, [0]);
    assert_eq!(budget.used(), 511);
    let mut short = Budget::new(510);
    assert_eq!(unnested(&rec, |n| short.charge(n)).unwrap_err().limit, 510);
    assert_eq!(short.used(), 511);
}

#[test]
fn a_prefix_box_can_miss_before_two_indexed_containers() {
    let mut loops = vec![circle(100.0, Sense::Forward), circle(5.0, Sense::Reversed)];
    loops.extend((1..PREFIX).map(|i| hole(10.0 + 3.0 * i as f64, 0.0, 0.5)));
    let first = loops.len();
    // These samples are in the first hole's box but outside its circle. The last lies
    // in both earlier squares, so the first tree hit must keep its original loop index.
    loops.extend([
        hole(4.5, 4.0, 1.0),
        hole(4.25, 4.0, 0.25),
        hole(4.375, 4.0, 0.0625),
    ]);
    let rec = plane(loops);
    // One outer query per hole, three misses against the circle and two exact hits.
    assert_eq!(
        compare(&rec, &[(first + 1, Some(first)), (first + 2, Some(first))]),
        (rec.loops.len() - 1) as u64 + 5
    );
}

#[test]
fn separated_holes_need_only_the_outer_queries() {
    let mut loops = vec![circle(100.0, Sense::Forward)];
    loops.extend((0..32).map(|i| hole(3.0 * f64::from(i), 0.0, 1.0)));
    let rec = plane(loops);
    assert_eq!(compare(&rec, &[]), 32);
    let mut exact = Budget::new(32);
    let mut hits = Vec::new();
    assert!(
        unnested_with(&rec, |n| exact.charge(n), |n| hits.push(n))
            .unwrap()
            .is_empty()
    );
    // Each query beyond the prefix finds only the hole itself.
    assert_eq!(hits.len(), 32);
    assert_eq!(hits.iter().sum::<usize>(), 32 - PREFIX);
    let mut short = Budget::new(31);
    assert_eq!(unnested(&rec, |n| short.charge(n)).unwrap_err().limit, 31);
    assert_eq!(short.used(), 32);
}

/// Four holes far off come first, so no prefix holds a sample and each search of the index meets
/// every larger square: about half of `n` squared hits for `n - 1` containments. They are paid for
/// as they are found, and the walk ends at a short grant or a late stop.
#[test]
fn hits_past_a_displaced_prefix_are_paid_for_as_they_are_found() {
    for n in [512_u32, 1024] {
        let far = (0..PREFIX).map(|i| hole(1e4 + 10.0 * i as f64, 0.0, 1.0));
        let squares = (1..=n).rev().map(|r| hole(0.0, 0.0, f64::from(r)));
        let rec = plane(far.chain(squares).collect());
        let (mut asked, mut looked, mut calls) = (0_u64, 0_u64, 0_u64);
        let mut hits = 0;
        let found = unnested_paid(
            &rec,
            whole,
            |work| {
                calls += 1;
                match work {
                    Work::Ask => asked += 1,
                    Work::Look(units) | Work::Read(units) => looked += units,
                }
                Ok::<(), ()>(())
            },
            |k| hits += k as u64,
        )
        .unwrap();
        assert_eq!(found, scan(&rec));
        let n = u64::from(n);
        assert_eq!((found.len() as u64, asked), (n - 1, n - 1));
        assert_eq!(hits, n * (n + 1) / 2);
        // each hit is looked at and sorted
        assert!(looked * LOOKS >= 2 * hits, "{looked}");

        let all = asked + looked;
        for (grant, enough) in [(all, true), (all - 1, false), (all / 2, false), (0, false)] {
            let mut budget = Budget::new(grant);
            let done = unnested_paid(&rec, whole, |w| budget.charge(w.units()), |_| {});
            assert_eq!(done.is_ok(), enough, "{grant} of {all}");
        }
        // a stop is seen at the next unit, wherever the walk is
        for late in [1, calls / 2, calls - 1] {
            let mut seen = 0;
            let stopped = unnested_paid(
                &rec,
                whole,
                |_| {
                    seen += 1;
                    if seen > late { Err(()) } else { Ok(()) }
                },
                |_| {},
            );
            assert!(stopped.is_err());
            assert_eq!(seen, late + 1);
        }
    }
}

/// Holes apart from each other without an outer loop ask no containment, but the index over them is
/// not free: nothing is built on a grant of nothing.
#[test]
fn the_index_is_paid_for_before_it_is_built() {
    let rec = plane(
        (0..32)
            .map(|i| hole(3.0 * f64::from(i), 0.0, 1.0))
            .collect(),
    );
    let mut none = Budget::new(0);
    let mut searches = 0;
    let done = unnested_paid(&rec, whole, |w| none.charge(w.units()), |_| searches += 1);
    assert!(done.is_err());
    assert_eq!(searches, 0);
    let mut budget = Budget::new(64);
    let done = unnested_paid(&rec, whole, |w| budget.charge(w.units()), |_| {});
    assert!(done.unwrap().is_empty());
    assert!(budget.used() > 0);
}

/// A ring of `n` lines round `(x, 0)`, counter-clockwise or clockwise.
fn divided(x: f64, r: f64, n: u32, ccw: bool) -> LoopRecord {
    let at = |i: u32| {
        let a = TAU * f64::from(i % n) / f64::from(n) * if ccw { 1.0 } else { -1.0 };
        Point2::new(x + r * fmath::cos(a), r * fmath::sin(a))
    };
    let line = |i: u32| {
        let curve = Curve2::Line(Line2::through(at(i), at(i + 1)).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let geom = UseGeom::Pcurve { curve, interval };
        EdgeUse::new(EdgeId::from_raw(i), Sense::Forward, geom)
    };
    LoopRecord::new((0..n).map(line).collect())
}

/// Two loops of many edges are paid for by their edges, not as two loops: a loop before it is copied, and
/// in small steps from there, so that a stop is heard late in the reading too. Nothing is asked after it.
#[test]
fn two_loops_of_many_edges_are_paid_for_as_they_are_read() {
    const N: u32 = 20_000;
    for (x, nested) in [(0.0, true), (30.0, false)] {
        let rec = plane(vec![divided(0.0, 10.0, N, true), divided(x, 2.0, N, false)]);
        let mut asked = Vec::new();
        let pay = |w: Work| {
            asked.push(w.units());
            Ok::<_, ()>(())
        };
        let failed = unnested_paid(&rec, PaidAlone::of, pay, |_| {}).unwrap();
        assert_eq!(failed.is_empty(), nested, "{failed:?}");
        assert!(failed.iter().all(|f| f.side == UvSide::Outside));
        let all: u64 = asked.iter().sum();
        assert!(all >= 2 * u64::from(N), "{all}");
        assert_eq!(asked[0], 1 + u64::from(N), "before the first copy");
        let steps = asked.len();
        assert!(steps > 100, "{steps}");

        let on = |limit: u64| {
            let mut budget = Budget::new(limit);
            let pay = |w: Work| budget.charge(w.units());
            unnested_paid(&rec, PaidAlone::of, pay, |_| {}).is_ok()
        };
        assert!(on(all) && !on(all - 1) && !on(u64::from(N)));

        for late in [1, steps / 3, steps / 2, steps - 1] {
            let mut seen = 0;
            let pay = |_| {
                seen += 1;
                if seen > late { Err(()) } else { Ok(()) }
            };
            assert!(unnested_paid(&rec, PaidAlone::of, pay, |_| {}).is_err());
            assert_eq!(seen, late + 1);
        }
    }
}

/// One more hole in a plate of many is asked against the outline alone, and reads two loops.
#[test]
fn one_more_hole_is_asked_about_alone() {
    let grid = |n: u32| (0..n).map(|k| hole(f64::from(k % 40), f64::from(k / 40), 0.3));
    let work = |n: u32| {
        let mut loops = vec![circle(100.0, Sense::Forward)];
        loops.extend(grid(n));
        loops.push(hole(-20.0, -20.0, 0.3));
        let rec = plane(loops);
        let _ = rec.is_bounded_region();
        let mut fresh = vec![false; rec.loops.len()];
        *fresh.last_mut().unwrap() = true;
        let mut asks = 0;
        let count = |w| {
            asks += u64::from(matches!(w, Work::Ask));
            Ok::<_, ()>(())
        };
        assert_eq!(unnested_since(&rec, &fresh, count).unwrap(), []);
        asks
    };
    assert_eq!((work(10), work(400)), (1, 1));
}

/// Each step of a question about one changed loop is paid for before it is done, the index of the boxes with it:
/// work refused at any of them ends it there.
#[test]
fn a_changed_hole_s_work_ends_where_it_is_not_paid() {
    let mut loops = vec![circle(100.0, Sense::Forward)];
    loops.extend((0..400).map(|k| hole(f64::from(k % 40), f64::from(k / 40), 0.3)));
    let rec = plane(loops);
    let _ = rec.is_bounded_region();
    let mut fresh = vec![false; rec.loops.len()];
    *fresh.last_mut().unwrap() = true;
    let (mut steps, mut looks) = (0, 0);
    let count = |w| {
        steps += 1;
        if let Work::Look(n) = w {
            looks += n;
        }
        Ok::<_, ()>(())
    };
    assert_eq!(unnested_since(&rec, &fresh, count).unwrap(), []);
    // 400 boxes read, one and then all placed, and a tree of eight levels over them
    assert!(looks >= (400 + 1 + 400 + 400 * 8) / LOOKS, "{looks}");
    for late in 0..steps {
        let mut seen = 0;
        let pay = |_| {
            seen += 1;
            if seen > late { Err(()) } else { Ok(()) }
        };
        assert!(unnested_since(&rec, &fresh, pay).is_err());
        assert_eq!(seen, late + 1);
    }
}
