// Written for solidcorex. Apache-2.0.
//! Runs of points on paper, as a drawing sets dimensions and leaders along them: the nearest
//! point of some, the parts of one outside a label's rectangle, how far some reach along a
//! line, and the way text beside a line reads.
//!
//! SolidCraft's `cad_geom::vec_geom` (pin 54472e42f5) under the same names, on typed points and
//! directions: its answers but for the last bits of unit directions.

use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

/// The least length that gives a direction on paper.
const LEAST: f64 = 1e-9;

/// The least squared length of a piece [`nearest_on_polylines`] measures to.
const LEAST_PIECE_SQ: f64 = 1e-24;

fn direction(v: Vec2) -> Option<UnitVec2> {
    let (length, unit) = v.length_and_unit()?;
    (length.is_finite() && length > LEAST).then_some(unit)
}

/// The point of the runs of points `lines` nearest `to`: each run is a line through its points
/// in order. Pieces shorter than `1e-12`, or with a number that is not finite, are passed over.
/// `None` when no piece is left, or no piece's distance from `to` is finite. Of pieces equally
/// near, the first. Where a product overflows, the point can be wrong or none: for example for a
/// piece longer than about `1e154`.
#[must_use]
pub fn nearest_on_polylines(lines: &[Vec<Point2>], to: Point2) -> Option<Point2> {
    let mut best: Option<(f64, Point2)> = None;
    for (&a, &b) in lines.iter().flat_map(|l| l.iter().zip(l.iter().skip(1))) {
        let along = (b - a).length_squared();
        if along.is_nan() || along < LEAST_PIECE_SQ {
            continue;
        }
        let (foot, _) = scx_num::line::nearest_on_segment_2d(to, a, b);
        let away = foot.distance(to);
        if away.is_finite() && best.is_none_or(|(least, _)| away < least) {
            best = Some((away, foot));
        }
    }
    best.map(|(_, foot)| foot)
}

/// The runs of a polyline outside a rectangle, given by its corners in order, with `gap` extra
/// space on all sides. The boundary itself is outside, but for rounding: a piece along it can be
/// cut away, for example along a side of a turned rectangle. A single point, a piece of no length
/// and a piece with a NaN give no run. Where a side at the first corner is not longer than `1e-9`,
/// or not finite, nothing is cut: the result is `points` as one run.
#[must_use]
pub fn polyline_outside_rect(
    points: &[Point2],
    [origin, right, _, top]: [Point2; 4],
    gap: f64,
) -> Vec<Vec<Point2>> {
    let (width, height) = (right - origin, top - origin);
    let (Some(u), Some(v)) = (direction(width), direction(height)) else {
        return vec![points.to_vec()];
    };
    let axes = [(u, width.length() + gap), (v, height.length() + gap)];
    // Liang and Barsky's clip in the rectangle's own axes: a piece with both ends outside can
    // still cross all of it.
    let inside = |a: Point2, b: Point2| {
        let (mut enter, mut exit) = (0.0_f64, 1.0_f64);
        for (axis, high) in axes {
            let from = (a - origin).dot(*axis);
            let delta = (b - a).dot(*axis);
            if delta == 0.0 {
                if from <= -gap || from >= high {
                    return None;
                }
                continue;
            }
            let (t0, t1) = ((-gap - from) / delta, (high - from) / delta);
            enter = enter.max(t0.min(t1));
            exit = exit.min(t0.max(t1));
            if enter >= exit {
                return None;
            }
        }
        Some((enter, exit))
    };
    let mut runs: Vec<Vec<Point2>> = Vec::new();
    let mut keep = |a: Point2, b: Point2| {
        if a == b {
            return;
        }
        match runs.last_mut() {
            Some(run) if run.last() == Some(&a) => run.push(b),
            _ => runs.push(vec![a, b]),
        }
    };
    for (&a, &b) in points.iter().zip(points.iter().skip(1)) {
        if let Some((enter, exit)) = inside(a, b) {
            if enter > 0.0 {
                keep(a, a.lerp(b, enter));
            }
            if exit < 1.0 {
                keep(a.lerp(b, exit), b);
            }
        } else {
            keep(a, b);
        }
    }
    runs
}

/// Where the line through `p` along `dir` (any length but zero) meets the straight lines `lines`
/// furthest from `p` each way, `p` itself being the nearest either end can be: what starts past
/// an end starts clear of them all. A line along `dir`, to a sine of `1e-12`, is passed over, also
/// where it crosses. So is a line of no length, and one with numbers that are not finite or so
/// large that the calculation overflows. `None` when `dir` has no length or a number of `p` or
/// `dir` is not finite.
#[must_use]
pub fn span_through(lines: &[[Point2; 2]], p: Point2, dir: Vec2) -> Option<[Point2; 2]> {
    let (_, u) = dir.length_and_unit().filter(|_| p.is_finite())?;
    let (mut low, mut high) = (0.0_f64, 0.0_f64);
    for &[a, b] in lines {
        let run = b - a;
        let across = u.cross(run);
        if across.abs() <= 1e-12 * run.length() {
            continue;
        }
        let from = a - p;
        // `p + t u = a + s run`: `t` along the line, `s` along the piece.
        let t = from.cross(run) / across;
        let s = from.cross(*u) / across;
        if t.is_finite() && (-1e-9..=1.0 + 1e-9).contains(&s) {
            low = low.min(t);
            high = high.max(t);
        }
    }
    Some([p + *u * low, p + *u * high])
}

/// How far `points` reach along `dir` (any length but zero) from the middle of `a` and `b`, as
/// `[low, high]`: `low` never above 0, `high` never below it. `None` when `dir` has no length or
/// is not finite, or a point's place along it is not finite. Without points it is `[0, 0]`,
/// whatever `a` and `b` are.
#[must_use]
pub fn reach_from_middle(points: &[Point2], a: Point2, b: Point2, dir: Vec2) -> Option<[f64; 2]> {
    let (_, u) = dir.length_and_unit()?;
    let middle = Point2::new((a.x + b.x) * 0.5, (a.y + b.y) * 0.5);
    let (mut low, mut high) = (0.0_f64, 0.0_f64);
    for &p in points {
        let d = (p - middle).dot(*u);
        if !d.is_finite() {
            return None;
        }
        low = low.min(d);
        high = high.max(d);
    }
    Some([low, high])
}

/// The way text set along the line from `a` to `b` runs, so that it reads from below or from
/// the right: the line's own direction, or the opposite one when that points left or straight
/// down. A unit direction with an x within `1e-9` of 0 counts as upright. `None` when the ends
/// are not more than `1e-9` apart, or their distance is not finite.
#[must_use]
pub fn reading_way(a: Point2, b: Point2) -> Option<UnitVec2> {
    let along = direction(b - a)?;
    let backwards = along.x < -LEAST || (along.x.abs() <= LEAST && along.y < 0.0);
    Some(if backwards { -along } else { along })
}

/// The directions leaving a run of points at its two ends, `[first, last]`, along its end
/// pieces. `chord`, from the first point towards the last, stands in where there is no end
/// piece, or its length is not more than `1e-9` or not finite.
#[must_use]
pub fn end_directions(points: &[Point2], chord: UnitVec2) -> [UnitVec2; 2] {
    let first = match points {
        [a, b, ..] => direction(*a - *b),
        _ => None,
    };
    let last = match points {
        [.., a, b] => direction(*b - *a),
        _ => None,
    };
    [first.unwrap_or(-chord), last.unwrap_or(chord)]
}

/// How far the points of a cylinder's chart (x along the axis, y the angle round it in radians)
/// lie from the straight line through the first and the last of them, as a length on the
/// cylinder of `radius` unrolled, where a helix is straight. `None` for fewer than two points, or
/// where the line's length is 0 or not finite. A point between the ends that is not finite does
/// not give `None`: it is passed over, or the answer is infinite.
#[must_use]
pub fn off_unrolled_chord(points: &[Point2], radius: f64) -> Option<f64> {
    let (a, b) = (points.first()?, points.last()?);
    let (dx, dy) = (b.x - a.x, (b.y - a.y) * radius);
    let length = fmath::hypot(dx, dy);
    if !(length.is_finite() && length > 0.0) {
        return None;
    }
    let off = |p: &Point2| ((p.x - a.x) * dy - (p.y - a.y) * radius * dx).abs() / length;
    Some(points.iter().map(off).fold(0.0, f64::max))
}

#[cfg(test)]
mod tests {
    use super::*;

    const fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn a_polyline_breaks_only_where_it_enters_the_padded_rectangle() {
        let rect = [p(-2., -1.), p(2., -1.), p(2., 1.), p(-2., 1.)];
        let outside = |line: &[Point2]| polyline_outside_rect(line, rect, 1.);
        assert_eq!(
            outside(&[p(-6., 0.), p(-5., 0.), p(5., 0.), p(6., 0.)]),
            [
                vec![p(-6., 0.), p(-5., 0.), p(-3., 0.)],
                vec![p(3., 0.), p(5., 0.), p(6., 0.)]
            ]
        );
        let along = [p(-4., 2.), p(4., 2.)];
        assert_eq!(outside(&along), [along.to_vec()], "the boundary is drawn");
        assert!(outside(&[p(0., 0.), p(2., 1.)]).is_empty());
        let flat = [p(0., 0.), p(0., 0.), p(0., 1.), p(0., 1.)];
        assert_eq!(polyline_outside_rect(&along, flat, 1.), [along.to_vec()]);
        // Turned into a 3-4-5 frame: the line's ends lie within the box round the padded
        // rectangle, but clear of its sides.
        let u = Vec2::new(0.6, 0.8);
        let v = u.perp();
        let tilted = rect.map(|q| (u * q.x + v * q.y).to_point());
        let line = [(v * 3.).to_point(), Point2::ORIGIN, (v * -3.).to_point()];
        let runs = polyline_outside_rect(&line, tilted, 1.);
        assert_eq!(runs.len(), 2);
        assert!(runs[0][1].distance((v * 2.).to_point()) < 1e-12);
        assert!(runs[1][0].distance((v * -2.).to_point()) < 1e-12);
    }

    #[test]
    fn text_along_a_line_reads_from_below_or_from_the_right() {
        let (o, right, up) = (p(0., 0.), p(10., 0.), p(0., 10.));
        assert_eq!(reading_way(o, right), Some(UnitVec2::X));
        assert_eq!(reading_way(right, o), Some(UnitVec2::X), "drawn leftwards");
        assert_eq!(reading_way(o, up), Some(UnitVec2::Y));
        assert_eq!(reading_way(up, o), Some(UnitVec2::Y), "drawn downwards");
        let slanted = reading_way(p(3., 4.), o).unwrap();
        assert!((*slanted - Vec2::new(0.6, 0.8)).length() < 1e-12);
        assert_eq!(reading_way(p(1., 1.), p(1., 1.)), None);
    }

    #[test]
    fn the_nearest_point_of_runs_of_points_is_on_the_nearest_piece() {
        let lines = [
            vec![p(0., 0.), p(10., 0.), p(10., 5.)],
            vec![p(0., 20.), p(10., 20.)],
        ];
        let near = |x: f64, y: f64| nearest_on_polylines(&lines, p(x, y));
        assert_eq!(near(4., 3.), Some(p(4., 0.)));
        assert_eq!(near(14., 3.), Some(p(10., 3.)), "a later piece of a run");
        assert_eq!(near(4., 16.), Some(p(4., 20.)), "the nearer run");
        assert_eq!(near(-6., 1.), Some(p(0., 0.)), "past an end, the end");
        assert_eq!(near(f64::NAN, 7.), None);
        let no_length = [vec![p(3., 3.), p(3., 3.)], vec![p(3., 3.)], Vec::new()];
        assert_eq!(nearest_on_polylines(&no_length, p(4., 7.)), None);
        assert_eq!(nearest_on_polylines(&[], p(4., 7.)), None);
    }

    /// A 100 by 60 rectangle: a vertical line through (40, 20) leaves it at y 0 and y 60; a
    /// point outside reaches back to the far side; a horizontal line meets the two upright sides
    /// only, not the sides it runs along.
    #[test]
    fn a_line_through_a_point_spans_the_lines_it_meets() {
        let c = [p(0., 0.), p(100., 0.), p(100., 60.), p(0., 60.)];
        let sides = [[c[0], c[1]], [c[1], c[2]], [c[2], c[3]], [c[3], c[0]]];
        let span = |at, x, y| span_through(&sides, at, Vec2::new(x, y));
        assert_eq!(span(p(40., 20.), 0., 3.), Some([p(40., 0.), p(40., 60.)]));
        assert_eq!(span(p(40., 80.), 0., -1.), Some([p(40., 80.), p(40., 0.)]));
        assert_eq!(span(p(40., 20.), 1., 0.), Some([p(0., 20.), p(100., 20.)]));
        assert_eq!(span(p(140., 20.), 0., 1.), Some([p(140., 20.); 2]));
        assert_eq!(span(p(40., 20.), 0., 0.), None);
        assert_eq!(span(p(f64::NAN, 20.), 0., 1.), None);
    }

    /// From the middle of (0, 10) and (0, 30), points reach 20 below and 40 above along y; along
    /// x, 5 either way, whatever the direction's length.
    #[test]
    fn points_reach_from_the_middle_each_way() {
        let points = [p(-5., 0.), p(5., 60.), p(0., 20.)];
        let reach = |points: &[Point2], x, y| {
            reach_from_middle(points, p(0., 10.), p(0., 30.), Vec2::new(x, y))
        };
        assert_eq!(reach(&points, 0., 2.), Some([-20., 40.]));
        assert_eq!(reach(&points, -1., 0.), Some([-5., 5.]));
        assert_eq!(reach(&[], 0., 1.), Some([0., 0.]));
        assert_eq!(reach(&points, 0., 0.), None);
    }

    #[test]
    fn a_run_leaves_its_ends_along_its_end_pieces_or_its_chord() {
        let run = [p(0., 0.), p(0., 2.), p(5., 2.)];
        assert_eq!(
            end_directions(&run, UnitVec2::X),
            [-UnitVec2::Y, UnitVec2::X]
        );
        let doubled = [p(1., 1.), p(1., 1.)];
        for short in [&doubled[..], &doubled[..1], &[]] {
            assert_eq!(
                end_directions(short, UnitVec2::Y),
                [-UnitVec2::Y, UnitVec2::Y]
            );
        }
    }

    /// A helix is straight on the unrolled cylinder; a point 1e-4 rad off it at radius 150 lies
    /// about 0.015 off the line (less by the line's slant).
    #[test]
    fn a_helix_is_straight_and_a_point_off_it_is_measured_as_a_length() {
        let helix: Vec<Point2> = (0..=16)
            .map(|i| p(10.0 + 9.0 * f64::from(i), 0.038 * f64::from(i)))
            .collect();
        assert!(off_unrolled_chord(&helix, 150.0).unwrap() < 1e-9);
        let mut bent = helix.clone();
        bent[8].y += 1e-4;
        let off = off_unrolled_chord(&bent, 150.0).unwrap();
        let expected = 0.015 * 144.0 / fmath::hypot(144.0, 0.608 * 150.0);
        assert!((off - expected).abs() < 1e-6, "{off}");
        assert!(off_unrolled_chord(&helix[..1], 150.0).is_none());
        assert!(off_unrolled_chord(&[helix[0], helix[0]], 150.0).is_none());
    }
}
