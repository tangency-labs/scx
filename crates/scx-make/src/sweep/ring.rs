// Written for solidcorex. Apache-2.0.
//! Whether a closed path of lines lies in one plane, for the section swept round it.
//!
//! The runs of such a path cut at its corners' mitres and united are the four sides mitred only in a
//! plane: out of it, where a line's mitres meet inside the section, the cuts leave more of the line
//! than its mitres do. The answer decides a route, so it must not hang on the corner the path starts
//! at nor on the way round it is walked: the plane is that of the whole ring, and all is read from the
//! ring's own first corner on (the least by its coordinates).

use core::cmp::Ordering;

use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Region;

use super::cornered::ends;
use super::{bent, walls};
use crate::error::MakeError;
use crate::frames::{Path, Piece, Rotation};

/// What a path is to a section swept round it ([`Ring::round`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Ring {
    /// Not a closed path of lines.
    No,
    /// One in a plane.
    Flat(Flat),
    /// One in no plane.
    Folded,
}

impl Ring {
    /// What `path` is to `profile`. A section with a hole is asked nothing of its plane: `No`, unread.
    ///
    /// The profile's outer loop, the path and `res` are all it hangs on, so one answer serves every
    /// decision of a sweep of the same three.
    ///
    /// # Errors
    ///
    /// Those of `pay` ([`plane_of`]).
    pub(super) fn round(
        profile: &Region,
        path: &Path,
        res: Resolution,
        pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
    ) -> Result<Self, MakeError> {
        if !profile.holes().is_empty() {
            return Ok(Self::No);
        }
        let lever = walls::farthest(profile.outer().segments());
        plane_of(path, res, lever, pay)
    }
}

/// The plane of a [`Ring`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Flat {
    /// Its unit normal, right-handed the way the ring is walked.
    pub(super) normal: UnitVec3,
    /// How far the farthest point of the section is carried off a plane parallel to it, the zone at
    /// most: nothing round a ring that lies in it exactly.
    pub(super) off: f64,
}

/// Whether `path` is a closed path of lines and, if it is, the plane it lies in.
///
/// It lies in one where its corners' heights over that plane (through the ring's area vector) differ
/// by the zone of `res` at most, and so do those of a point of the section `lever` from the path,
/// carried round the corners as the sweep carries it.
///
/// `pay` is asked for each piece before it is read and for each corner before each time it is, in
/// proportion to the pieces in all; an open path costs nothing.
///
/// # Errors
///
/// Those of `pay`, at once.
fn plane_of(
    path: &Path,
    res: Resolution,
    lever: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Ring, MakeError> {
    if !path.is_closed(res) {
        return Ok(Ring::No);
    }
    // each corner halfway between the end of the one line and the start of the next, the same from
    // both sides; a joint within a line is none
    let halfway = |before: &Piece, at: &Piece| {
        let (p, q) = (ends(before).1, ends(at).0);
        Point3::new(0.5 * (p.x + q.x), 0.5 * (p.y + q.y), 0.5 * (p.z + q.z))
    };
    let mut corners: Vec<Point3> = Vec::new();
    let mut closing: Option<(&Piece, &Piece)> = None;
    for (piece, _, corner) in path.joints() {
        pay(1)?;
        if !matches!(piece, Piece::Line { .. }) {
            return Ok(Ring::No);
        }
        if let Some((_, before)) = closing
            && corner.is_some()
        {
            corners.push(halfway(before, piece));
        }
        closing = Some((closing.map_or(piece, |(first, _)| first), piece));
    }
    if let Some((first, last)) = closing
        && !bent::goes_on(last, first)
    {
        corners.push(halfway(last, first));
    }
    Ok(flat(&corners, lever, res.zone().mm(), pay)?.map_or(Ring::Folded, Ring::Flat))
}

/// The plane the closed polygon `corners` lies in for a section reaching `lever`
/// ([`plane_of`]); `None` where it lies in none. The same from every corner, and the opposite for the
/// polygon walked the other way.
fn flat(
    corners: &[Point3],
    lever: f64,
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Option<Flat>, MakeError> {
    if corners.len() < 3 {
        return Ok(None);
    }
    pay(corners.len())?;
    let there = least_first(corners.to_vec(), pay)?;
    pay(corners.len())?;
    let back = least_first(corners.iter().rev().copied().collect(), pay)?;
    let turned = order(&back, &there, pay)? == Ordering::Less;
    let ring = if turned { back } else { there };
    let flat = canonical(&ring, lever, zone, pay)?;
    Ok(flat.map(|flat| {
        let normal = if turned { -flat.normal } else { flat.normal };
        Flat { normal, ..flat }
    }))
}

/// [`flat`] of the corners in the ring's own order.
fn canonical(
    ring: &[Point3],
    lever: f64,
    zone: f64,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Option<Flat>, MakeError> {
    let Some(&first) = ring.first() else {
        return Ok(None);
    };
    let sides = || ring.iter().zip(ring.iter().cycle().skip(1));
    let mut area = Vec3::ZERO;
    for (&p, &q) in sides() {
        pay(1)?;
        area += (p - first).cross(q - first);
    }
    let Some(normal) = area.normalized() else {
        return Ok(None);
    };
    let n = normal.as_vec();
    let mut heights = Span::NONE;
    for p in ring {
        pay(1)?;
        heights.take((*p - first).dot(n));
    }
    if heights.width() > zone {
        return Ok(None);
    }
    // the plane's normal as the section sees it on each line, and how far that wanders: what a
    // point `lever` from the path is carried off a plane parallel to the ring's
    let mut carried = Rotation::IDENTITY;
    let mut before: Option<(Vec3, [Vec3; 2])> = None;
    let mut wander = [Span::NONE; 2];
    for (&p, &q) in sides() {
        pay(1)?;
        let Some(to) = (q - p).normalized().map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        let axes = if let Some((from, axes)) = before {
            let turn = from.cross(to);
            if let Some(axis) = turn.normalized() {
                let angle = fmath::atan2(turn.length(), from.dot(to));
                carried = Rotation::about(axis, angle).after(&carried);
            }
            axes
        } else {
            let Some(u) = to.cross(n).normalized() else {
                return Ok(None);
            };
            [u.as_vec(), n.cross(u.as_vec())]
        };
        before = Some((to, axes));
        let seen = carried.inverse().apply(n);
        for (span, axis) in wander.iter_mut().zip(axes) {
            span.take(seen.dot(axis));
        }
    }
    let off = lever * fmath::hypot(wander[0].width(), wander[1].width());
    Ok((off <= zone).then_some(Flat { normal, off }))
}

/// The least and the most of some values.
#[derive(Clone, Copy)]
struct Span(f64, f64);

impl Span {
    const NONE: Self = Self(f64::MAX, f64::MIN);

    fn take(&mut self, v: f64) {
        *self = Self(self.0.min(v), self.1.max(v));
    }

    fn width(self) -> f64 {
        self.1 - self.0
    }
}

fn compare(a: &Point3, b: &Point3) -> Ordering {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
}

/// `a` and `b` compared corner by corner, each paid for.
fn order(
    a: &[Point3],
    b: &[Point3],
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Ordering, MakeError> {
    for (p, q) in a.iter().zip(b) {
        pay(1)?;
        let found = compare(p, q);
        if found.is_ne() {
            return Ok(found);
        }
    }
    Ok(Ordering::Equal)
}

/// `ring` from the corner that makes it least, corner by corner: a ring that comes through its least
/// corner twice is still taken from one place, in a time that grows with its corners alone, each comparison paid for.
fn least_first(
    mut ring: Vec<Point3>,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Vec<Point3>, MakeError> {
    let n = ring.len();
    let (mut i, mut j, mut same) = (0, 1, 0);
    while i < n && j < n && same < n {
        pay(1)?;
        let (Some(a), Some(b)) = (ring.get((i + same) % n), ring.get((j + same) % n)) else {
            break;
        };
        match compare(a, b) {
            Ordering::Equal => {
                same += 1;
                continue;
            }
            Ordering::Greater => i += same + 1,
            Ordering::Less => j += same + 1,
        }
        if i == j {
            j += 1;
        }
        same = 0;
    }
    pay(n)?;
    ring.rotate_left(i.min(j) % n.max(1));
    Ok(ring)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::Defect;

    /// [`super::flat`] with nothing to pay.
    fn flat(corners: &[Point3], lever: f64, zone: f64) -> Option<Flat> {
        super::flat(corners, lever, zone, &mut |_| Ok(())).unwrap()
    }

    /// A ring is paid for as it is walked, twice as much for twice the corners, whether it lies in a
    /// plane, only its last corner leaves it, or its last piece is no line; and where the pay ends
    /// the walk ends. A ring that is one side over and over is walked no longer.
    #[test]
    fn a_ring_is_paid_for_as_it_is_walked() {
        let res = Resolution::DEFAULT;
        let at = |k: usize, n: usize, high: f64| {
            let (y, x) = fmath::sin_cos(core::f64::consts::TAU * k as f64 / n as f64);
            let z = if k + 1 == n { high } else { 0.0 };
            Point3::new(50.0 * x, 50.0 * y, z)
        };
        let polygon = |n: usize, high: f64, round: bool| {
            let pieces: Vec<Piece> = (0..n)
                .map(|k| {
                    let (from, to) = (at(k, n, high), at((k + 1) % n, n, high));
                    if round && k + 1 == n {
                        let angle = core::f64::consts::TAU / n as f64;
                        let axis = Vec3::Z.normalized().unwrap();
                        return Piece::Arc {
                            centre: Point3::ORIGIN,
                            axis,
                            start: from,
                            angle,
                        };
                    }
                    Piece::Line { from, to }
                })
                .collect();
            Path::new(&pieces, res).unwrap()
        };
        // what is found and paid with `limit` to spend, and how often `pay` was asked after it ended
        let walk = |path: &Path, limit: usize| {
            let (mut paid, mut late) = (0, 0);
            let found = plane_of(path, res, 0.3, &mut |n| {
                late += usize::from(paid > limit);
                paid += n;
                if paid > limit {
                    return Err(MakeError::Defect(Defect::Interval));
                }
                Ok(())
            });
            assert_eq!(late, 0);
            (found.ok(), paid)
        };
        for (high, round) in [(0.0, false), (1.0, false), (0.0, true)] {
            let mut before: Option<usize> = None;
            for n in [16, 32, 64, 128, 256] {
                let what = format!("{n} corners, last {high} high, last round {round}");
                let path = polygon(n, high, round);
                let (found, whole) = walk(&path, usize::MAX);
                match found.unwrap() {
                    Ring::Flat(_) => assert!(high == 0.0 && !round, "{what}"),
                    Ring::Folded => assert!(high > 0.0, "{what}"),
                    Ring::No => assert!(round, "{what}"),
                }
                assert!(whole >= n && whole <= 16 * n, "{what}: {whole}");
                if let Some(half) = before {
                    assert!(whole <= 2 * half + 16, "{what}: {whole} after {half}");
                    assert!(2 * whole >= 3 * half, "{what}: {whole} after {half}");
                }
                before = Some(whole);
                for limit in (0..whole).step_by(1 + n / 16).chain([whole - 1]) {
                    assert_eq!(walk(&path, limit).0, None, "{what}, {limit} of {whole}");
                }
            }
        }
        // the same three corners time and again: the least comes back every third
        let mut costs = [100, 200].map(|times| {
            let three = [at(0, 3, 0.0), at(1, 3, 0.0), at(2, 3, 0.0)];
            let corners = three.repeat(times);
            let mut paid = 0;
            let mut pay = |n: usize| {
                paid += n;
                Ok(())
            };
            assert!(
                super::flat(&corners, 0.3, 1e-5, &mut pay)
                    .unwrap()
                    .is_some()
            );
            paid
        });
        costs[0] *= 2;
        assert!(costs[1] <= costs[0] + 16, "{costs:?}");
    }

    /// The answer is the same from every corner and the opposite walked back, also where the ring
    /// comes through its least corner twice, and also at the last height that is flat.
    #[test]
    fn a_rings_plane_is_the_same_from_every_corner_and_both_ways_round() {
        let p = |c: [f64; 3]| Point3::new(c[0], c[1], c[2]);
        let four = |h: f64| {
            let c = [
                [-0.3, 0.0, h],
                [0.0, -0.075, 0.0],
                [0.3, 0.0, h],
                [0.0, 0.1, 0.0],
            ];
            c.map(p).to_vec()
        };
        let six = |h: f64| {
            let c = [
                [-1.0, 0.0, 0.0],
                [2.0, -1.0, h],
                [3.0, 0.5, 0.0],
                [-1.0, 0.0, 0.0],
                [1.0, 2.0, h],
                [-0.5, 3.0, 0.0],
            ];
            c.map(p).to_vec()
        };
        let zone = 1e-5;
        let mut answers = [0, 0];
        for ring in [&four as &dyn Fn(f64) -> Vec<Point3>, &six] {
            for k in 0..400 {
                let corners = ring(f64::from(k) * 5e-8);
                let first = flat(&corners, 0.1, zone);
                let turned = first.map(|f| Flat {
                    normal: -f.normal,
                    ..f
                });
                answers[usize::from(first.is_some())] += 1;
                for start in 0..corners.len() {
                    let mut c = corners.clone();
                    c.rotate_left(start);
                    assert_eq!(flat(&c, 0.1, zone), first, "{k}, from {start}");
                    c.reverse();
                    assert_eq!(flat(&c, 0.1, zone), turned, "{k}, back from {start}");
                }
            }
        }
        assert!(answers.iter().all(|&n| n > 100), "{answers:?}");
        // a section that reaches ten times as far leaves the plane sooner
        assert!(flat(&four(5e-6), 0.1, zone).is_some());
        assert!(flat(&four(5e-6), 1.0, zone).is_none());
    }
}
