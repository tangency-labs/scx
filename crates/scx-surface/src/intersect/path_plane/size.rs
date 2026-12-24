// Written for solidcorex. Apache-2.0.
//! Whether a stretch of the path is a place or a length: whether its diameter, the largest
//! distance between two of its points, is within the zone.
//!
//! The diameter is the path's own: it depends on neither the world's axes nor on where the
//! path is cut. Boxes about parts of the stretch bound it from above and points of the path from
//! below; pairs of parts are halved until each is decided. Two straight parts are farthest apart
//! at their ends.

use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::Reading;
use super::law::Work;
use crate::error::SurfaceError;

/// A part of one curve of the path, over its parameter.
#[derive(Clone, Copy, Debug)]
pub(super) struct Segment {
    pub(super) piece: usize,
    pub(super) from: f64,
    pub(super) to: f64,
}

/// A part of the stretch: a run of segments, or a part of one.
struct Cell {
    hold: Point3<Ivl>,
    ends: [Point3; 2],
    /// The part of one curve, and whether it is straight; none for a run of segments.
    part: Option<(Segment, bool)>,
    halves: Option<[usize; 2]>,
    /// The rounding of its points.
    off: f64,
}

fn hull(a: &Point3<Ivl>, b: &Point3<Ivl>) -> Point3<Ivl> {
    Point3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

/// The largest distance between a point of `a` and one of `b`.
fn farthest(a: &Point3<Ivl>, b: &Point3<Ivl>) -> f64 {
    let side = |a: Ivl, b: Ivl| (a.hi - b.lo).max(b.hi - a.lo);
    Vec3::new(side(a.x, b.x), side(a.y, b.y), side(a.z, b.z)).length()
}

fn cell(path: &Reading<'_>, s: Segment) -> Option<Cell> {
    let read = path.read.get(s.piece)?;
    let curve = read.curve;
    let off = |t: f64| read.off(path.target, t).point;
    let ends = [curve.point(s.from), curve.point(s.to)];
    // Between two places of the path a curve of degree one has no knot.
    let straight = read.straight();
    let hold = if straight || s.from >= s.to {
        let point = |p: Point3| p.map(|x| Ivl::new(x, x));
        hull(&point(ends[0]), &point(ends[1]))
    } else {
        curve.enclose_over(s.from, s.to)
    };
    Some(Cell {
        hold,
        ends,
        part: Some((s, straight)),
        halves: None,
        off: off(s.from).max(off(s.to)),
    })
}

/// Whether the diameter of the segments together is within the path's tolerance, to rounding.
pub(super) fn within(
    path: &Reading<'_>,
    segments: &[Segment],
    work: &mut Work<'_>,
) -> Result<bool, SurfaceError> {
    let tol = path.tol;
    let mut cells: Vec<Cell> = segments.iter().filter_map(|s| cell(path, *s)).collect();
    let Some(start) = cells.first().map(|c| c.ends[0]) else {
        return Ok(true);
    };
    if cells
        .iter()
        .any(|c| c.ends.iter().any(|p| p.distance(start) > tol))
    {
        return Ok(false);
    }
    // The runs of segments, pair by pair up to the whole.
    let mut level: Vec<usize> = (0..cells.len()).collect();
    while level.len() > 1 {
        let mut up = Vec::with_capacity(level.len().div_ceil(2));
        for pair in level.chunks(2) {
            up.push(match pair {
                &[a, b] => {
                    let (Some(p), Some(q)) = (cells.get(a), cells.get(b)) else {
                        continue;
                    };
                    let run = Cell {
                        hold: hull(&p.hold, &q.hold),
                        ends: [p.ends[0], q.ends[1]],
                        part: None,
                        halves: Some([a, b]),
                        off: p.off.max(q.off),
                    };
                    cells.push(run);
                    cells.len() - 1
                }
                one => one.first().copied().unwrap_or(0),
            });
        }
        level = up;
    }
    let whole = level.first().copied().unwrap_or(0);
    let mut pairs = vec![(whole, whole)];
    while let Some((i, j)) = pairs.pop() {
        let (Some(a), Some(b)) = (cells.get(i), cells.get(j)) else {
            continue;
        };
        if farthest(&a.hold, &b.hold) <= tol {
            continue;
        }
        work.step()?;
        let apart = |p: &Point3| b.ends.iter().any(|q| p.distance(*q) > tol);
        if a.ends.iter().any(apart) {
            return Ok(false);
        }
        let straight = |c: &Cell| c.part.is_some_and(|(_, straight)| straight);
        let size = |c: &Cell| farthest(&c.hold, &c.hold);
        if (straight(a) && straight(b)) || size(a).max(size(b)) <= a.off.max(b.off) {
            continue;
        }
        let split = if size(a) >= size(b) { i } else { j };
        let Some([l, r]) = halves(path, &mut cells, split) else {
            continue;
        };
        if i == j {
            pairs.extend([(l, l), (r, r), (l, r)]);
        } else {
            let other = if split == i { j } else { i };
            pairs.extend([(l, other), (r, other)]);
        }
    }
    Ok(true)
}

/// The cell's two halves, made once; none where its parameter has no number between its ends.
fn halves(path: &Reading<'_>, cells: &mut Vec<Cell>, i: usize) -> Option<[usize; 2]> {
    let c = cells.get(i)?;
    if c.halves.is_some() {
        return c.halves;
    }
    let (s, _) = c.part?;
    let mid = 0.5 * (s.from + s.to);
    if !(s.from < mid && mid < s.to) {
        return None;
    }
    let (l, r) = (
        cell(path, Segment { to: mid, ..s })?,
        cell(path, Segment { from: mid, ..s })?,
    );
    let n = cells.len();
    cells.extend([l, r]);
    cells.get_mut(i)?.halves = Some([n, n + 1]);
    Some([n, n + 1])
}
