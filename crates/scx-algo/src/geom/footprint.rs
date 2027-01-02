// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/footprint.rs` (pin
// 08ddd4cd09), which has no upstream (original plane geometry). Changes: points are `Point2`
// and a region is a [`Region`]; where all regions together give `false`, each region that the
// path reaches is also tested alone (the pin tests only all together, so one region can hide a
// path that runs through another: `bug:region-beside-another-hides-a-path`); the cuts of a step
// are kept in one list for all steps, only those on the step, and each at most twice. An answer
// `true` of the pin and the answers for one region are unchanged.
//! Whether a path seen in a sketch plane runs through the inside of a profile, not only along
//! its outline or through one of its corners: the wall of a body an extrusion runs along, seen
//! along the extrusion, meets the profile's footprint only so.

use scx_num::vector2d::Point2;

/// A region of a profile: its outer loop and then its holes, each loop a list of corners that
/// closes back to its first. A point lies in it when it lies in the outer loop and in none of
/// the holes (even-odd).
pub type Region = Vec<Vec<Point2>>;

/// The least clearance a run's middle needs, however short the run (the pin's floor).
const RUN_CLEARANCE_FLOOR: f64 = 1e-9;

/// Whether the polyline `path` runs through the inside of one of `regions`, not only along
/// their outline or through one of its corners.
///
/// The answer is `true` where the test below gives `true` for all regions together or for one
/// region alone, with only its own loops. So a region that touches or overlaps another does not
/// hide a path that runs through it. The pin tests only all regions together. A region that no
/// step of `path` reaches is not tested alone: no point of `path` lies in it. A single point is
/// tested for each region.
///
/// Each step of `path` is split where it meets the outline (where it crosses a loop, and level
/// with each loop corner). It runs inside where a piece's middle lies in a region farther than
/// `margin` from every loop, or where a run of pieces in a region, from one crossing of a loop
/// to the next, has its middle farther from every loop than a quarter of the run's length: a
/// run across a profile thinner than `margin` is as long as the profile is wide and its middle
/// half that from the outline, while a sliver between a round wall's samples and the outline's
/// lies far closer to the outline than that. A run goes on over the samples of `path` (and,
/// where `path` closes back to its first point within `margin`, over that seam); one that
/// starts where `path` starts or ends where it ends crosses nothing. A single point runs inside
/// where it lies in a region farther than `margin` from every loop.
///
/// Only the middles of the pieces and of the runs are tested. So `false` does not show that no
/// point of `path` lies in a region farther than `margin` from every loop.
#[must_use]
pub fn path_runs_inside(path: &[Point2], regions: &[Region], margin: f64) -> bool {
    runs_inside(path, regions, margin)
        || (regions.len() > 1
            && regions
                .iter()
                .any(|r| reaches(path, r) && runs_inside(path, std::slice::from_ref(r), margin)))
}

/// Whether a step of `path` is not [`apart`] from the outer loop of `region`. A single point is
/// not compared: the answer is `true`.
fn reaches(path: &[Point2], region: &[Vec<Point2>]) -> bool {
    let Some(outer) = region.first() else {
        return false;
    };
    path.len() < 2
        || path
            .windows(2)
            .any(|w| matches!(*w, [p, q] if !apart(p, q, outer)))
}

/// Whether the box of `corners` and the box of the step from `p` to `q` are apart along an axis.
/// The comparisons are exact, and one with a NaN is `false`.
fn apart(p: Point2, q: Point2, corners: &[Point2]) -> bool {
    corners.iter().all(|c| c.x > p.x && c.x > q.x)
        || corners.iter().all(|c| c.x < p.x && c.x < q.x)
        || corners.iter().all(|c| c.y > p.y && c.y > q.y)
        || corners.iter().all(|c| c.y < p.y && c.y < q.y)
}

/// The test of [`path_runs_inside`] for all of `regions` together.
fn runs_inside(path: &[Point2], regions: &[Region], margin: f64) -> bool {
    let edges: Vec<(Point2, Point2)> = regions
        .iter()
        .flatten()
        .flat_map(|l| loop_edges(l))
        .collect();
    let held = |q: Point2| regions.iter().any(|r| in_region(r, q));
    let clear = |q: Point2| {
        edges
            .iter()
            .map(|&(a, b)| scx_num::line::distance_to_segment_2d(q, a, b))
            .fold(f64::INFINITY, f64::min)
    };
    if let [q] = path[..] {
        return held(q) && clear(q) > margin;
    }
    // The pieces of `path` between where it meets the outline, in order, each with whether it
    // lies in a region.
    let mut pieces: Vec<(Point2, Point2, bool)> = Vec::new();
    let mut ts: Vec<f64> = Vec::new();
    for w in path.windows(2) {
        let &[p, q] = w else { continue };
        let r = q - p;
        let len2 = r.length_squared();
        ts.clear();
        ts.push(0.0);
        ts.push(1.0);
        for &(a, b) in &edges {
            let s = b - a;
            let den = r.x * s.y - r.y * s.x;
            let o = a - p;
            if den != 0.0 {
                push_cut(&mut ts, (o.x * s.y - o.y * s.x) / den);
            }
            if len2 > 0.0 {
                push_cut(&mut ts, o.dot(r) / len2);
            }
        }
        ts.sort_by(f64::total_cmp);
        keep_cuts_twice(&mut ts);
        for t in ts.windows(2) {
            let &[t0, t1] = t else { continue };
            let (a, b) = (p + r * t0, p + r * t1);
            let m = midpoint(a, b);
            let inside = held(m);
            if inside && clear(m) > margin {
                return true;
            }
            pieces.push((a, b, inside));
        }
    }
    let closed = match (path.first(), path.last()) {
        (Some(&first), Some(&last)) => first.distance(last) <= margin,
        _ => false,
    };
    // A closed path is read from a piece outside every region, so no run is cut at its seam;
    // an open one from its start, so a run that starts there has no crossing before it.
    let from = if closed {
        match pieces.iter().position(|&(_, _, inside)| !inside) {
            Some(i) => i,
            None => return false,
        }
    } else {
        0
    };
    let mut run: Vec<(Point2, Point2)> = Vec::new();
    let mut crossed = closed;
    for &(a, b, inside) in pieces.iter().cycle().skip(from).take(pieces.len()) {
        if inside {
            run.push((a, b));
        } else {
            if crossed && run_crosses(&run, held, clear) {
                return true;
            }
            run.clear();
            crossed = true;
        }
    }
    // A closed path's last run ends at the piece it was read from, outside every region.
    closed && run_crosses(&run, held, clear)
}

/// Puts the cut `t` in `ts` where it is on the step, from 0 to 1.
fn push_cut(ts: &mut Vec<f64>, t: f64) {
    if (0.0..=1.0).contains(&t) {
        ts.push(t);
    }
}

/// Drops from the sorted cuts `ts` each that stands there more than twice.
///
/// Two equal cuts have an empty piece between them, and its middle, the cut itself, is tested as
/// any other: without it some paths would no longer be told to run inside. A third equal cut only
/// gives the same empty piece again, which changes no answer.
fn keep_cuts_twice(ts: &mut Vec<f64>) {
    let mut twice = false;
    ts.dedup_by(|t, last| {
        let same = t.to_bits() == last.to_bits();
        let drop = same && twice;
        twice = same;
        drop
    });
}

/// The point half way from `a` to `b`, as the pin's `(a + b) * 0.5`.
fn midpoint(a: Point2, b: Point2) -> Point2 {
    Point2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5)
}

/// Whether `run`, the pieces of a path in a region between two crossings of its outline, has
/// its middle in the region farther from the outline than a quarter of the run's length.
fn run_crosses(
    run: &[(Point2, Point2)],
    held: impl Fn(Point2) -> bool,
    clear: impl Fn(Point2) -> f64,
) -> bool {
    let length: f64 = run.iter().map(|(a, b)| a.distance(*b)).sum();
    let mut left = length / 2.0;
    for &(a, b) in run {
        let step = a.distance(b);
        if left <= step {
            let m = if step > 0.0 {
                a + (b - a) * (left / step)
            } else {
                a
            };
            return held(m) && clear(m) > (length / 4.0).max(RUN_CLEARANCE_FLOOR);
        }
        left -= step;
    }
    false
}

/// Each corner of `corners` with the next one, the last with the first.
fn loop_edges(corners: &[Point2]) -> impl Iterator<Item = (Point2, Point2)> + '_ {
    let next = corners.iter().cycle().skip(1);
    corners.iter().zip(next).map(|(&a, &b)| (a, b))
}

/// Whether `q` lies in `region`: in its outer loop (the first) and in none of its holes.
fn in_region(region: &[Vec<Point2>], q: Point2) -> bool {
    match region.split_first() {
        Some((outer, holes)) => in_loop(outer, q) && !holes.iter().any(|h| in_loop(h, q)),
        None => false,
    }
}

/// Whether `q` lies in the closed loop `corners`, by the even-odd rule.
fn in_loop(corners: &[Point2], q: Point2) -> bool {
    loop_edges(corners)
        .filter(|&(a, b)| {
            (a.y > q.y) != (b.y > q.y) && q.x < a.x + (q.y - a.y) / (b.y - a.y) * (b.x - a.x)
        })
        .count()
        % 2
        == 1
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn path(points: &[[f64; 2]]) -> Vec<Point2> {
        points.iter().map(|&[x, y]| p(x, y)).collect()
    }

    /// A 10 x 10 square from (0, 0) to (10, 10).
    fn square() -> Region {
        vec![path(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]])]
    }

    /// A profile far thinner than the margin: x within 1/256 of 0, y within 1.
    fn thin() -> Region {
        let w = 1.0 / 256.0;
        vec![path(&[[-w, -1.0], [w, -1.0], [w, 1.0], [-w, 1.0]])]
    }

    const MARGIN: f64 = 1.0 / 64.0;

    #[test]
    fn a_path_through_the_middle_runs_inside() {
        assert!(path_runs_inside(
            &path(&[[-5.0, 5.0], [15.0, 5.0]]),
            &[square()],
            MARGIN
        ));
        assert!(path_runs_inside(&path(&[[5.0, 5.0]]), &[square()], MARGIN));
    }

    #[test]
    fn a_path_along_the_outline_or_through_a_corner_does_not() {
        assert!(!path_runs_inside(
            &path(&[[0.0, -5.0], [0.0, 15.0]]),
            &[square()],
            MARGIN
        ));
        assert!(!path_runs_inside(
            &path(&[[-1.0, 1.0], [1.0, -1.0]]),
            &[square()],
            MARGIN
        ));
        assert!(!path_runs_inside(&path(&[[0.0, 5.0]]), &[square()], MARGIN));
    }

    #[test]
    fn a_path_just_inside_the_outline_all_round_does_not() {
        // A round wall flush with a round profile: its samples lie inside the profile's
        // chords.
        let e = 1e-6;
        let ring = path(&[
            [e, e],
            [10.0 - e, e],
            [10.0 - e, 10.0 - e],
            [e, 10.0 - e],
            [e, e],
        ]);
        assert!(!path_runs_inside(&ring, &[square()], MARGIN));
    }

    #[test]
    fn a_hole_is_not_inside() {
        let mut framed = square();
        framed.push(path(&[[2.0, 2.0], [8.0, 2.0], [8.0, 8.0], [2.0, 8.0]]));
        assert!(!path_runs_inside(
            &path(&[[5.0, 5.0]]),
            &[framed.clone()],
            MARGIN
        ));
        assert!(path_runs_inside(&path(&[[1.0, 5.0]]), &[framed], 0.5));
    }

    #[test]
    fn a_path_across_a_profile_thinner_than_the_margin_runs_inside() {
        assert!(path_runs_inside(
            &path(&[[-1.0, 0.0], [1.0, 0.0]]),
            &[thin()],
            MARGIN
        ));
    }

    #[test]
    fn a_crossing_split_by_a_sample_inside_a_thin_profile_still_runs_inside() {
        let split = path(&[[-1.0, 0.0], [0.0, 0.0], [1.0, 0.0]]);
        assert!(path_runs_inside(&split, &[thin()], MARGIN));
    }

    #[test]
    fn a_crossing_split_by_the_seam_of_a_closed_path_still_runs_inside() {
        // The only crossing of the thin profile is the bottom side, at the seam (0, 0).
        let closed = path(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 5.0],
            [-1.0, 5.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ]);
        assert!(path_runs_inside(&closed, &[thin()], MARGIN));
    }

    /// A region from `x0` to `x1`, as high as [`square`].
    fn strip(x0: f64, x1: f64) -> Region {
        vec![path(&[[x0, 0.0], [x1, 0.0], [x1, 10.0], [x0, 10.0]])]
    }

    /// solidcore tests only all regions together (`bug:region-beside-another-hides-a-path`).
    #[test]
    fn a_region_that_touches_or_overlaps_another_does_not_hide_a_path_through_both() {
        // Each strip is about 1 wide, so its middle is 0.5 from its loop: more than the margin 0.4,
        // and more than a quarter of the run for the margins above 0.5.
        let across = path(&[[-5.0, 5.0], [7.0, 5.0]]);
        let back = path(&[[7.0, 5.0], [-5.0, 5.0]]);
        let turned = path(&[
            [1.25, -3.0],
            [1.25, 5.0],
            [7.0, 5.0],
            [7.0, -3.0],
            [1.25, -3.0],
        ]);
        let pairs = [
            [strip(0.0, 1.0), strip(1.0, 2.0)],
            [strip(0.0, 1.0), strip(0.5, 1.5)],
            [strip(0.0, 1.0), strip(0.0, 1.0)],
            [strip(0.0, 1.0), strip(1.001, 2.0)],
        ];
        for [a, b] in pairs {
            for margin in [0.4, 0.6, 2.0] {
                for way in [&across, &back] {
                    assert!(path_runs_inside(way, std::slice::from_ref(&a), margin));
                    assert!(path_runs_inside(way, std::slice::from_ref(&b), margin));
                    assert!(path_runs_inside(way, &[a.clone(), b.clone()], margin));
                    assert!(path_runs_inside(way, &[b.clone(), a.clone()], margin));
                }
            }
        }
        // One region that holds the path is sufficient, and a region far away changes nothing.
        let far = strip(50.0, 60.0);
        assert!(path_runs_inside(&turned, &[far.clone(), square()], MARGIN));
        assert!(!path_runs_inside(&turned, &[far], MARGIN));
        assert!(!path_runs_inside(&across, &[], MARGIN));
    }

    #[test]
    fn a_path_reaches_a_region_that_one_of_its_steps_is_not_apart_from() {
        let way = path(&[[-5.0, -3.0], [-5.0, 5.0], [0.0, 5.0], [0.0, 30.0]]);
        // The steps end at x = 0 and pass it: a region that begins there is reached, and one a
        // rounding step farther is not, nor is one between the steps' boxes.
        assert!(reaches(&way, &strip(0.0, 1.0)));
        assert!(!reaches(&way, &strip(f64::from_bits(1), 1.0)));
        assert!(!reaches(
            &way,
            &[path(&[[-4.0, 6.0], [-1.0, 6.0], [-1.0, 9.0]])]
        ));
        // The same path the other way, a single point and a region without a loop.
        let back: Vec<Point2> = way.iter().rev().copied().collect();
        assert!(reaches(&back, &strip(0.0, 1.0)));
        assert!(reaches(&path(&[[7.0, 5.0]]), &strip(0.0, 1.0)));
        assert!(!reaches(&way, &[]));
        // No comparison with a NaN shows that a step is apart from a region.
        for bad in [[f64::NAN, 5.0], [f64::NAN, f64::NAN]] {
            assert!(reaches(&way, &[path(&[[2.0, 0.0], bad, [2.0, 10.0]])]));
            assert!(reaches(&path(&[[-5.0, 5.0], bad]), &strip(0.0, 1.0)));
        }
    }

    #[test]
    fn a_path_along_the_shared_edge_of_two_regions_runs_inside_none() {
        assert!(!path_runs_inside(
            &path(&[[1.0, -5.0], [1.0, 15.0]]),
            &[strip(0.0, 1.0), strip(1.0, 2.0)],
            MARGIN
        ));
    }

    /// Two squares with one common corner: a path through that corner alone enters neither, and
    /// one along the diagonal runs through both.
    #[test]
    fn a_path_through_the_common_corner_of_two_regions_runs_inside_only_where_it_enters_one() {
        let low = vec![path(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])];
        let high = vec![path(&[[1.0, 1.0], [2.0, 1.0], [2.0, 2.0], [1.0, 2.0]])];
        let between = [[-1.0, 3.0], [1.0, 1.0], [3.0, -1.0]];
        let through = [[-1.0, -1.0], [1.0, 1.0], [3.0, 3.0]];
        for both in [[low.clone(), high.clone()], [high, low]] {
            for margin in [1e-6, 0.3, 0.6, 2.0] {
                // with a point at the corner and without one, each way
                for (way, inside) in [(between, false), (through, true)] {
                    let [a, b, c] = way;
                    for p in [path(&[a, b, c]), path(&[a, c]), path(&[c, b, a])] {
                        assert_eq!(
                            path_runs_inside(&p, &both, margin),
                            inside,
                            "{p:?} {margin}"
                        );
                    }
                }
            }
        }
    }

    /// The second region is shorter, so the path leaves the shared edge along the first one's
    /// outline. It goes into neither until it turns.
    #[test]
    fn a_path_along_a_shared_edge_runs_inside_only_where_it_turns_into_a_region() {
        let short = vec![path(&[[1.0, 2.0], [2.0, 2.0], [2.0, 8.0], [1.0, 8.0]])];
        for both in [[strip(0.0, 1.0), short.clone()], [short, strip(0.0, 1.0)]] {
            let along = path(&[[1.0, -5.0], [1.0, 5.0], [1.0, 15.0]]);
            for margin in [1e-6, 0.4, 2.0] {
                assert!(!path_runs_inside(&along, &both, margin));
            }
            for margin in [1e-6, 0.4] {
                for x in [-5.0, 7.0] {
                    let turns = path(&[[1.0, -5.0], [1.0, 5.0], [x, 5.0]]);
                    assert!(path_runs_inside(&turns, &both, margin), "{x} {margin}");
                }
            }
        }
    }

    #[test]
    fn a_cut_of_another_region_still_finds_a_deep_middle() {
        // The path ends in the first region, 1 from its loop. Alone, the middles of its pieces are
        // all too near the loop. The loop of the second region cuts the path once more.
        let across = path(&[[3.0, 1.0], [1.0, 4.0]]);
        let first = vec![path(&[[0.0, 1.0], [2.0, 1.0], [2.0, 6.0], [0.0, 6.0]])];
        let second = vec![path(&[[2.0, 1.0], [5.0, 1.0], [5.0, 3.0], [2.0, 3.0]])];
        assert!(path_runs_inside(
            &path(&[[1.0, 4.0]]),
            std::slice::from_ref(&first),
            0.5
        ));
        assert!(!path_runs_inside(
            &across,
            std::slice::from_ref(&first),
            0.5
        ));
        assert!(path_runs_inside(
            &across,
            &[first.clone(), second.clone()],
            0.5
        ));
        assert!(path_runs_inside(&across, &[second, first], 0.5));
    }

    #[test]
    fn a_path_that_starts_or_ends_inside_a_thin_profile_does_not_cross_it() {
        assert!(!path_runs_inside(
            &path(&[[0.0, 0.0], [1.0, 0.0]]),
            &[thin()],
            MARGIN
        ));
        assert!(!path_runs_inside(
            &path(&[[-1.0, 0.0], [0.0, 0.0]]),
            &[thin()],
            MARGIN
        ));
    }

    #[test]
    fn a_cut_is_kept_twice_at_most() {
        let kept = |ts: &[f64]| {
            let mut ts = ts.to_vec();
            keep_cuts_twice(&mut ts);
            ts
        };
        assert_eq!(kept(&[]), []);
        assert_eq!(kept(&[0.0, 1.0]), [0.0, 1.0]);
        assert_eq!(kept(&[0.0, 0.5, 0.5, 1.0]), [0.0, 0.5, 0.5, 1.0]);
        assert_eq!(
            kept(&[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]),
            [0.0, 0.0, 0.5, 1.0, 1.0]
        );
        // the two zeros are two cuts
        assert_eq!(kept(&[-0.0, -0.0, -0.0, 0.0, 0.0, 0.0]).len(), 4);
    }

    /// The step's only piece deeper than the margin is the empty one between two equal cuts.
    #[test]
    fn a_cut_met_twice_is_tested_itself() {
        let regions = [
            vec![path(&[[4.0, 6.0], [4.0, 5.0], [0.0, 1.0], [3.0, 6.0]])],
            vec![path(&[[6.0, 5.0], [0.0, 0.0], [5.0, 1.0], [5.0, 5.0]])],
        ];
        let step = path(&[[0.0, 6.0], [3.0, 4.0]]);
        assert!(path_runs_inside(&step, &regions, 1.0));
    }

    /// The line of an edge cuts a step past the edge's ends too, and the pieces' middles go by
    /// that: this path is told to run inside only with such a cut.
    #[test]
    fn a_cut_past_an_edge_s_end_counts() {
        let corners = [
            [4.0, 1.0],
            [3.0, 2.0],
            [4.0, 5.0],
            [2.0, 6.0],
            [5.0, 4.0],
            [1.0, 0.0],
        ];
        let bent = path(&[[2.0, 1.0], [4.0, 2.0], [5.0, 0.0]]);
        assert!(path_runs_inside(&bent, &[vec![path(&corners)]], 0.3));
    }
}
