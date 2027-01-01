// Written for solidcorex. Apache-2.0.
//! End-joining and simplifying (research 79 DX9): ends within the gap join and ends outside
//! do not, each join is reported with its gap, the joined chain is exact and builds a
//! region, and a simplified run keeps every input point within the stated distance. The pin's
//! `sketch_import` truths (a square whose ends miss by 5e-5 closes at 1e-4 and not at 1e-6;
//! runs of lines become one line; gaps and other entities end a run; Douglas-Peucker keeps
//! what its tolerance cannot reach) are ported as geometry.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_base::hash::Rng;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{EndRef, JoinError, PieceEnd, Region, Segment, Sense, join, simplify};

fn res(mm: f64) -> Resolution {
    Resolution::new(Length::from_mm(mm)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p(a.0, a.1), p(b.0, b.1))
}

/// A 10 mm square drawn as four lines whose ends miss by `miss` at every corner.
fn gappy_square(miss: f64) -> Vec<Segment> {
    vec![
        line((0.0, 0.0), (10.0, 0.0)),
        line((10.0 + miss, 0.0), (10.0, 10.0)),
        line((10.0, 10.0 + miss), (0.0, 10.0)),
        line((0.0, 10.0 - miss), (0.0, 0.0)),
    ]
}

#[test]
fn ends_within_the_gap_join_and_ends_outside_do_not() {
    let sq = gappy_square(5e-5);
    let j = join(&sq, res(1e-4)).unwrap();
    assert_eq!(j.chains.len(), 1);
    assert!(j.chains[0].closed);
    assert_eq!(j.joins.len(), 4);
    let tighter = join(&sq, res(1e-6)).unwrap();
    // Only the corner at the origin is exact, so only it joins.
    assert_eq!(tighter.joins.len(), 1);
    assert_eq!(tighter.joins[0].gap, 0.0);
    assert_eq!(tighter.chains.len(), 3);
    assert!(tighter.chains.iter().all(|c| !c.closed));
}

#[test]
fn the_gap_is_inclusive_and_each_join_reports_its_distance() {
    // Ends 3 and 4 apart: exactly 5 by 3-4-5, which is representable.
    let pieces = [line((0.0, 0.0), (1.0, 0.0)), line((4.0, 4.0), (9.0, 0.0))];
    let at5 = join(&pieces, res(5.0)).unwrap();
    assert_eq!(at5.joins.len(), 1);
    let jn = at5.joins[0];
    assert_eq!(jn.gap, 5.0);
    assert_eq!(
        (jn.a, jn.b),
        (
            EndRef {
                piece: 0,
                end: PieceEnd::End
            },
            EndRef {
                piece: 1,
                end: PieceEnd::Start
            }
        )
    );
    assert_eq!(jn.at, p(2.5, 2.0));
    let below = join(&pieces, res(4.999)).unwrap();
    assert!(below.joins.is_empty());
}

#[test]
fn a_joined_chain_has_exact_joints_and_builds_a_region_at_any_resolution() {
    let j = join(&gappy_square(5e-5), res(1e-4)).unwrap();
    let c = &j.chains[0];
    for i in 0..c.segments.len() {
        let next = &c.segments[(i + 1) % c.segments.len()];
        assert_eq!(c.segments[i].end(), next.start(), "joint {i}");
    }
    // A resolution far below the gap: the joints are exact, so it closes anyway.
    let region = Region::new(c.segments.clone(), vec![], res(1e-9)).unwrap();
    assert!((region.area() - 100.0).abs() < 1e-3);
    // Each end moved by half the gap, at most.
    for jn in &j.joins {
        assert!(jn.gap <= 1e-4);
    }
    // The input as given does not close at that resolution.
    assert!(Region::new(gappy_square(5e-5), vec![], res(1e-9)).is_err());
}

#[test]
fn order_and_direction_of_the_pieces_do_not_change_the_chain() {
    let base = gappy_square(4e-5);
    let reference = join(&base, res(1e-4)).unwrap();
    let mut rng = Rng::new(0xD9);
    for _ in 0..40 {
        // Shuffle and reverse some pieces.
        let mut idx: Vec<usize> = (0..4).collect();
        for i in (1..4).rev() {
            let k = (rng.next_u64() % (i as u64 + 1)) as usize;
            idx.swap(i, k);
        }
        let pieces: Vec<Segment> = idx
            .iter()
            .map(|&i| {
                if rng.next_u64() & 1 == 0 {
                    base[i]
                } else {
                    base[i].reversed()
                }
            })
            .collect();
        let j = join(&pieces, res(1e-4)).unwrap();
        assert_eq!(j.chains.len(), 1);
        assert!(j.chains[0].closed);
        assert_eq!(j.joins.len(), 4);
        // The same four joints, as points.
        let mut a: Vec<(u64, u64)> = j
            .joins
            .iter()
            .map(|x| (x.at.x.to_bits(), x.at.y.to_bits()))
            .collect();
        let mut b: Vec<(u64, u64)> = reference
            .joins
            .iter()
            .map(|x| (x.at.x.to_bits(), x.at.y.to_bits()))
            .collect();
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b);
        // The chain's least piece runs forward.
        let least = j.chains[0].members.iter().map(|m| m.piece).min().unwrap();
        let m = j.chains[0]
            .members
            .iter()
            .find(|m| m.piece == least)
            .unwrap();
        assert!(!m.reversed);
        Region::new(j.chains[0].segments.clone(), vec![], res(1e-9)).unwrap();
    }
}

#[test]
fn arcs_circles_and_open_chains() {
    // A D: a line and a semicircle (centre (5,0), radius 5, counter-clockwise from (10,0)
    // to (0,0)), the arc's start 3e-5 off the line's end.
    let d = [
        line((0.0, 0.0), (10.0, 0.0)),
        Segment::arc(p(5.0, 0.0), p(10.0, 3e-5), p(0.0, 0.0), Sense::Forward),
    ];
    let j = join(&d, res(1e-4)).unwrap();
    assert_eq!(j.chains.len(), 1);
    assert!(j.chains[0].closed);
    assert_eq!(j.joins.len(), 2);
    // A circle is a closed chain of its own with no joins; a stray line stays open.
    let pieces = [
        Segment::circle(p(50.0, 50.0), 3.0, Sense::Forward),
        line((0.0, 0.0), (1.0, 0.0)),
        line((1.0 + 1e-5, 0.0), (1.0, 1.0)),
    ];
    let j = join(&pieces, res(1e-4)).unwrap();
    assert_eq!(j.chains.len(), 2);
    assert!(j.chains[0].closed && j.chains[0].members[0].piece == 0);
    assert!(!j.chains[1].closed);
    assert_eq!(j.chains[1].segments.len(), 2);
    assert_eq!(j.joins.len(), 1);
}

#[test]
fn a_piece_never_closes_on_itself_and_a_t_takes_only_the_nearest() {
    let tiny = [line((0.0, 0.0), (1e-6, 0.0))];
    let j = join(&tiny, res(1e-4)).unwrap();
    assert!(j.joins.is_empty());
    assert!(!j.chains[0].closed);
    // Three ends near one point: the two nearest join; the third stays open.
    let t = [
        line((-5.0, 0.0), (0.0, 0.0)),
        line((2e-5, 0.0), (5.0, 0.0)),
        line((5e-5, 0.0), (0.0, 5.0)),
    ];
    let j = join(&t, res(1e-4)).unwrap();
    assert_eq!(j.joins.len(), 1);
    assert_eq!(j.joins[0].gap, 2e-5);
    assert_eq!(j.chains.len(), 2);
}

#[test]
fn a_piece_that_is_not_finite_is_refused() {
    let pieces = [
        line((0.0, 0.0), (1.0, 0.0)),
        line((f64::NAN, 0.0), (1.0, 1.0)),
    ];
    let e = join(&pieces, res(1e-4)).unwrap_err();
    assert_eq!(e, JoinError::NotFinite { piece: 1 });
    assert_eq!(e.name(), "join_not_finite");
}

// ---- simplify ------------------------------------------------------------------------

fn dist_to(pt: Point2, s: &Segment) -> f64 {
    let (a, b) = (s.start(), s.end());
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let l2 = dx * dx + dy * dy;
    let t = (((pt.x - a.x) * dx + (pt.y - a.y) * dy) / l2).clamp(0.0, 1.0);
    fmath::hypot(pt.x - (a.x + t * dx), pt.y - (a.y + t * dy))
}

fn dist_to_all(pt: Point2, segs: &[Segment]) -> f64 {
    segs.iter()
        .map(|s| dist_to(pt, s))
        .fold(f64::INFINITY, f64::min)
}

fn polyline(pts: &[(f64, f64)]) -> Vec<Segment> {
    pts.windows(2).map(|w| line(w[0], w[1])).collect()
}

#[test]
fn a_straight_run_becomes_one_line_and_gaps_and_arcs_end_a_run() {
    let run = polyline(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)]);
    let s = simplify(&run, Length::from_mm(0.01), false);
    assert!(s.complete);
    assert_eq!(s.segments, [line((0.0, 0.0), (3.0, 0.0))]);
    let gap = [line((0.0, 0.0), (1.0, 0.0)), line((2.0, 0.0), (3.0, 0.0))];
    assert_eq!(simplify(&gap, Length::from_mm(0.01), false).segments, gap);
    let arc = Segment::arc(p(5.0, 0.0), p(4.0, 0.0), p(6.0, 0.0), Sense::Forward);
    let mixed = [
        line((0.0, 0.0), (1.0, 0.0)),
        line((1.0, 0.0), (2.0, 0.0)),
        arc,
    ];
    assert_eq!(
        simplify(&mixed, Length::from_mm(0.01), false).segments,
        [line((0.0, 0.0), (2.0, 0.0)), arc]
    );
}

#[test]
fn douglas_peucker_keeps_the_ends_and_what_the_distance_cannot_reach() {
    let zig = polyline(&[(0.0, 0.0), (1.0, 0.1), (2.0, 0.0), (3.0, 0.1), (4.0, 0.0)]);
    assert_eq!(simplify(&zig, Length::from_mm(0.05), false).segments, zig);
    assert_eq!(
        simplify(&zig, Length::from_mm(0.2), false).segments,
        [line((0.0, 0.0), (4.0, 0.0))]
    );
    let two = [line((0.0, 0.0), (4.0, 0.0))];
    assert_eq!(simplify(&two, Length::from_mm(0.2), false).segments, two);
}

#[test]
fn every_input_point_stays_within_the_distance() {
    let mut rng = Rng::new(0xD91);
    for case in 0..30 {
        // A noisy sine as a run of lines, a few hundred vertices.
        let n = 50 + (rng.next_u64() % 300) as usize;
        let pts: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let x = i as f64 * 0.1;
                (x, 3.0 * fmath::sin(x * 0.7) + 0.02 * rng.next_signed_unit())
            })
            .collect();
        let run = polyline(&pts);
        let tol = [0.01, 0.05, 0.3][case % 3];
        let s = simplify(&run, Length::from_mm(tol), false);
        assert!(s.complete);
        assert!(s.segments.len() < run.len(), "case {case}");
        // The ends are kept and the pieces still meet end to end.
        assert_eq!(s.segments[0].start(), run[0].start());
        assert_eq!(s.segments.last().unwrap().end(), run.last().unwrap().end());
        for w in s.segments.windows(2) {
            assert_eq!(w[0].end(), w[1].start());
        }
        for &(x, y) in &pts {
            let d = dist_to_all(p(x, y), &s.segments);
            assert!(d <= tol, "case {case}: {d} > {tol}");
        }
        // And every point of every input edge, by midpoints.
        for w in pts.windows(2) {
            let m = p((w[0].0 + w[1].0) / 2.0, (w[0].1 + w[1].1) / 2.0);
            assert!(dist_to_all(m, &s.segments) <= tol);
        }
    }
}

#[test]
fn a_closed_loop_keeps_three_corners_and_its_seam_is_not_special() {
    // A square drawn with a midpoint on every side, starting mid-side.
    let pts = [
        (5.0, 0.0),
        (10.0, 0.0),
        (10.0, 5.0),
        (10.0, 10.0),
        (5.0, 10.0),
        (0.0, 10.0),
        (0.0, 5.0),
        (0.0, 0.0),
        (5.0, 0.0),
    ];
    let sq = polyline(&pts);
    let s = simplify(&sq, Length::from_mm(0.01), true);
    assert!(s.complete);
    assert!(s.segments.len() >= 3 && s.segments.len() < 8);
    for w in 0..s.segments.len() {
        assert_eq!(
            s.segments[w].end(),
            s.segments[(w + 1) % s.segments.len()].start()
        );
    }
    Region::new(s.segments.clone(), vec![], res(1e-9)).unwrap();
    for &(x, y) in &pts {
        assert!(dist_to_all(p(x, y), &s.segments) <= 0.01);
    }
    // A distance larger than the loop cannot take it below three corners.
    let coarse = simplify(&sq, Length::from_mm(100.0), true);
    assert!(coarse.segments.len() >= 3);
    // A loop of lines and an arc is cut at the arc, so a run across the seam is one run.
    let d = [
        Segment::arc(p(5.0, 0.0), p(10.0, 0.0), p(0.0, 0.0), Sense::Forward),
        line((0.0, 0.0), (0.0, -2.0)),
        line((0.0, -2.0), (0.0, -4.0)),
        line((0.0, -4.0), (10.0, -4.0)),
        line((10.0, -4.0), (10.0, -2.0)),
        line((10.0, -2.0), (10.0, 0.0)),
    ];
    let s = simplify(&d, Length::from_mm(0.01), true);
    assert_eq!(s.segments.len(), 4);
    assert_eq!(s.segments[0], d[0]);
}

#[test]
fn a_distance_that_is_not_positive_changes_nothing() {
    let run = polyline(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(simplify(&run, Length::from_mm(d), false).segments, run);
    }
}

#[test]
fn join_then_simplify_then_a_region() {
    // A dense disc outline drawn in loose pieces: joined, thinned within 0.01 and a region.
    let n = 400;
    let pts: Vec<Point2> = (0..n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            p(20.0 * fmath::cos(a), 20.0 * fmath::sin(a))
        })
        .collect();
    let mut pieces = Vec::new();
    for i in 0..n as usize {
        let (a, b) = (pts[i], pts[(i + 1) % n as usize]);
        // Each piece's start is nudged by 1e-6.
        pieces.push(Segment::line(p(a.x + 1e-6, a.y), b));
    }
    let j = join(&pieces, res(1e-4)).unwrap();
    assert_eq!(j.chains.len(), 1);
    assert_eq!(j.joins.len(), 400);
    let c = &j.chains[0];
    let s = simplify(&c.segments, Length::from_mm(0.01), c.closed);
    assert!(s.segments.len() < 400 / 2);
    for q in &pts {
        assert!(dist_to_all(*q, &s.segments) <= 0.01);
    }
    let region = Region::new(s.segments, vec![], res(1e-6)).unwrap();
    assert!((region.area() - core::f64::consts::PI * 400.0).abs() < 400.0 * 0.01 * 6.3 + 1.0);
}

/// A closed loop of lines simplifies to the same segments, in the same order, from every
/// vertex it can be given from: an L with a node in each straight run
/// and one sagging 1e-4 off its side (a corner kept at 1e-6, dropped at 1e-3).
#[test]
fn a_closed_loop_simplifies_alike_from_every_start() {
    let nodes = [
        (3.0, 1.0),
        (6.0, 1.0),
        (6.0, 4.0),
        (6.0, 7.0),
        (3.0, 7.0),
        (0.0, 7.0),
        (0.0, 4.0),
        (0.0, 1.0 + 1e-4),
        (0.0, 0.0),
        (1.5, 0.0),
        (3.0, 0.0),
    ];
    let loop_of = |order: &[(f64, f64)]| -> Vec<Segment> {
        (0..order.len())
            .map(|i| line(order[i], order[(i + 1) % order.len()]))
            .collect()
    };
    for tol in [1e-6, 1e-3] {
        let reference = simplify(&loop_of(&nodes), Length::from_mm(tol), true);
        assert!(reference.complete);
        for start in 0..nodes.len() {
            let mut rotated = nodes.to_vec();
            rotated.rotate_left(start);
            let s = simplify(&loop_of(&rotated), Length::from_mm(tol), true);
            assert_eq!(s.segments, reference.segments, "tol {tol}, start {start}");
        }
        // Closed, and every input node within the tolerance of the result.
        let n = reference.segments.len();
        for w in 0..n {
            assert_eq!(
                reference.segments[w].end(),
                reference.segments[(w + 1) % n].start()
            );
        }
        for &(x, y) in &nodes {
            assert!(dist_to_all(p(x, y), &reference.segments) <= tol + 1e-12);
        }
    }
}

/// A square of 4 with a node in its left side: the node goes and the four corners stay, whichever
/// of the zeros are -0, and a corner keeps the signs it was given with.
#[test]
fn a_closed_loop_simplifies_alike_whatever_the_signs_of_its_zeros() {
    let want = polyline(&[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0), (0.0, 0.0)]);
    for signs in 0..32_u32 {
        let z = |k: u32| if (signs >> k) & 1 == 1 { -0.0 } else { 0.0 };
        let nodes = [
            (z(0), z(1)),
            (4.0, z(2)),
            (4.0, 4.0),
            (z(3), 4.0),
            (z(4), 2.0),
        ];
        let given: Vec<Segment> = (0..5).map(|i| line(nodes[i], nodes[(i + 1) % 5])).collect();
        let s = simplify(&given, Length::from_mm(0.01), true);
        assert!(s.complete);
        assert_eq!(s.segments, want, "{nodes:?}");
        let corner = s.segments[0].start();
        let bits = [corner.x, corner.y].map(f64::to_bits);
        assert_eq!(bits, [z(0), z(1)].map(f64::to_bits), "{nodes:?}");
    }
}
