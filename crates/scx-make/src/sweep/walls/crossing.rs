// Written for solidcorex. Apache-2.0.
//! A plain sweep that runs into itself where its path comes back (issue 638).
//!
//! The walls carry the profile piece by piece and hold two neighbouring pieces apart at their
//! joint. Nothing there looks at two pieces that are not neighbours: a path of lines that comes
//! back and crosses its own first leg gives one closed body whose legs run through each other,
//! its volume counting the crossing twice. This module finds such a pair and names its two
//! pieces and the place ([`Refusal::PiecesMeet`]). The sweep is then cut at every corner and its
//! runs united (`cornered::parted`), what two of them share one volume of the body; the refusal
//! stands where that cannot be done.
//!
//! - **Which pieces are asked** ([`Back::near`]). Each piece is held in a convex hull: the
//!   profile placed at its two ends (on the mitre planes, or square to the path), and for an
//!   arc, cut so that no part turns more than a quarter turn, also where the tangents at the
//!   part's two ends meet. Two pieces whose boxes are apart, or whose hulls are apart along one
//!   of a few directions ([`Stretch::apart`]), do not meet; an arc's parts are halved until they
//!   are shown apart or [`HALVINGS`] is reached. An overlap within the resolution counts as
//!   apart, as it does for a closed path's lines (`cornered`, PF4042), so legs that only touch
//!   are not asked. Most paths end here, having paid for a box per piece.
//! - **What decides** ([`Back::crossed`]). The walls of the pieces left are asked by the body
//!   check's own test ([`scx_check::faces_cross_pairs`]) whether they cross. So a sweep that
//!   built is united or refused only where the full check finds its walls faulty, and by a
//!   proof: a pair of walls the test leaves undecided, or runs out of [`PAIR_WORK`] on, counts
//!   as clear.
//!
//! It reads the finished walls, so it holds for each way a run's walls are made: a corner's
//! mitre, a vertex turned in place on an axis, a run cut back to its mitre planes (`cornered`).
//!
//! **Legs that touch** ([`Back::touching`]). Where two corners stand closer than their mitres,
//! `cornered` unites the runs, and what two runs share is one volume of the union. Two legs that
//! touch along a line and share none have no union that is a solid, and the Boolean fails there.
//! The two pieces and the place are then named in its stead.

use scx_algo::box_tree::BoxTree;
use scx_algo::geom::line::{line_line_closest_point, segment_point_distance};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_check::{CheckError, Finding};
use scx_num::budget::{Budget, Stopped};
use scx_num::extent3d::Extent3d;

use super::super::SweepFaces;
use super::{
    Defect, FaceId, Frame, G1_TANGENTS, Made, MakeError, PI, Path, Piece, Place, Point2, Point3,
    Refusal, Region, Rotation, Segment, Station, UnitVec3, Vec2, Vec3, Wall, bisector,
    extent_along, farthest, fmath, joint_stations,
};

/// [`Refusal::PiecesMeet`] for two pieces in either order.
pub(in crate::sweep) fn meet((a, b): (usize, usize), at: Point3) -> Refusal {
    Refusal::PiecesMeet {
        first: a.min(b),
        second: a.max(b),
        at,
    }
}

/// `made`, the walls' plain sweep of `profile` from `plane` along the whole of `path`, where no
/// two of its pieces are proved to cross.
///
/// # Errors
///
/// [`Refusal::PiecesMeet`] ([`Back::crossed`]); a [`Defect`] when a station does not place.
pub(in crate::sweep) fn clear(
    made: Made<SweepFaces>,
    profile: &Region,
    plane: &Frame,
    path: &Path,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let res = cx.doc.resolution();
    let back = Back::of(
        profile.outer().segments(),
        (plane.x().as_vec(), plane.y().as_vec()),
        (path, path.is_closed(res)),
        [None; 2],
        res.zone().mm(),
    )?;
    let faces = &made.faces;
    let of = |piece: usize| {
        let mut of = wall_faces(faces.walls.get(piece));
        if piece == 0 {
            of.extend(&faces.start);
        }
        if piece + 1 == faces.walls.len() {
            of.extend(&faces.end);
        }
        of
    };
    back.crossed(&made.body, of, cx)?;
    Ok(made)
}

/// The faces of a piece's walls.
pub(in crate::sweep) fn wall_faces(walls: Option<&Vec<Vec<Wall>>>) -> Vec<FaceId> {
    walls
        .into_iter()
        .flatten()
        .flatten()
        .flat_map(Wall::faces)
        .collect()
}

/// The most a part of an arc turns: its hull reaches no farther than where the tangents at its
/// ends meet, a little over `0.41` radii past a quarter turn's chord middle.
const PART_TURN: f64 = 0.5 * PI;

/// The most pairs of parts two arcs' hulls are halved into before their walls are asked
/// ([`parted`]): a bound on work, not on the answer. It parts two half circles some 10 mm in
/// radius whose walls keep 2e-5 mm between them.
const HALVINGS: usize = 4096;

/// The most work the crossing test spends on one pair of walls on average, under a second or so:
/// the check's own bound is minutes, which two walls that all but touch along an arc could take.
/// A pair it runs out on is undecided. Two cylinders crossing at an angle, one through the other
/// by 2e-5 to 0.5 mm, take up to a tenth of it, the most of any crossing measured.
const PAIR_WORK: u64 = 1 << 18;

/// A path piece, or a part of an arc piece, with the section at its two ends.
#[derive(Debug, Clone, Copy)]
struct Stretch {
    piece: usize,
    start: Place,
    end: Place,
    /// An arc's: a point of its axis, the unit axis and the angle.
    turn: Option<(Point3, UnitVec3, f64)>,
}

/// What two stretches are read by: the profile's outer loop (or chain), its box and its reach.
struct Drawn<'s> {
    segments: &'s [Segment],
    lo: Point2,
    hi: Point2,
    farthest: f64,
}

impl<'s> Drawn<'s> {
    fn new(segments: &'s [Segment]) -> Self {
        let (x, y) = (
            extent_along(segments, Vec2::new(1.0, 0.0)),
            extent_along(segments, Vec2::new(0.0, 1.0)),
        );
        Self {
            segments,
            lo: Point2::new(x.0, y.0),
            hi: Point2::new(x.1, y.1),
            farthest: farthest(segments),
        }
    }

    /// A bound on the least and the most of the profile placed at `place` along `d`, from its
    /// box and its reach alone.
    fn bound(&self, place: &Place, d: Vec3) -> (f64, f64) {
        let (x, y) = (place.ex.dot(d), place.ey.dot(d));
        let across = |k: f64, lo: f64, hi: f64| (k * lo).min(k * hi);
        let lo = across(x, self.lo.x, self.hi.x) + across(y, self.lo.y, self.hi.y);
        let hi = -(across(-x, self.lo.x, self.hi.x) + across(-y, self.lo.y, self.hi.y));
        let round = self.farthest * fmath::hypot(x, y);
        let at = (place.at - Point3::ORIGIN).dot(d);
        (at + lo.max(-round), at + hi.min(round))
    }

    /// The least and the most of the profile placed at `place` along `d`.
    fn along(&self, place: &Place, d: Vec3) -> (f64, f64) {
        let (lo, hi) = extent_along(self.segments, Vec2::new(place.ex.dot(d), place.ey.dot(d)));
        let at = (place.at - Point3::ORIGIN).dot(d);
        (at + lo, at + hi)
    }
}

/// The nearest points of the segments `a` and `b`; of two that run side by side, those in the
/// middle of the stretch they share.
fn nearest(a: [Point3; 2], b: [Point3; 2]) -> [Point3; 2] {
    let (va, vb) = (a[1] - a[0], b[1] - b[0]);
    let foot = |p: Point3, on: [Point3; 2]| {
        let (d, t) = segment_point_distance(on[0], on[1], p);
        (d, on[0] + (on[1] - on[0]) * t)
    };
    match line_line_closest_point(a[0], va, b[0], vb) {
        Some((s, t)) if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) => {
            return [a[0] + va * s, b[0] + vb * t];
        }
        Some(_) => {}
        None => {
            let [s, t] = b.map(|p| segment_point_distance(a[0], a[1], p).1);
            let p = a[0] + va * (0.5 * (s + t));
            return [p, foot(p, b).1];
        }
    }
    let ends = [
        (foot(b[0], a), b[0], false),
        (foot(b[1], a), b[1], false),
        (foot(a[0], b), a[0], true),
        (foot(a[1], b), a[1], true),
    ];
    let mut best = (f64::INFINITY, [a[0], b[0]]);
    for ((d, q), p, of_a) in ends {
        if d < best.0 {
            best = (d, if of_a { [p, q] } else { [q, p] });
        }
    }
    best.1
}

impl Stretch {
    fn straight(piece: usize, start: Place, end: Place) -> Self {
        Self {
            piece,
            start,
            end,
            turn: None,
        }
    }

    /// The arc from the section `start` turning `angle` about `axis` through `centre`.
    fn arc(piece: usize, start: Place, centre: Point3, axis: UnitVec3, angle: f64) -> Self {
        let turn = Rotation::about(axis, angle);
        let end = Place {
            at: centre + turn.apply(start.at - centre),
            ex: turn.apply(start.ex),
            ey: turn.apply(start.ey),
            rigid: start.rigid,
        };
        Self {
            piece,
            start,
            end,
            turn: Some((centre, axis, angle)),
        }
    }

    /// The two halves of an arc.
    fn halves(&self) -> Option<[Self; 2]> {
        let (centre, axis, angle) = self.turn?;
        let first = Self::arc(self.piece, self.start, centre, axis, 0.5 * angle);
        let second = Self::arc(self.piece, first.end, centre, axis, 0.5 * angle);
        Some([first, second])
    }

    /// The sections whose hull holds the stretch: its ends', and for an arc each profile point
    /// where the tangents of its circle at the two ends meet, `tan(angle / 2)` of its distance
    /// from the axis on along the first: an affine image of the profile, as a section is.
    fn sections(&self) -> impl Iterator<Item = Place> {
        let apex = self.turn.map(|(centre, axis, angle)| {
            let (sin, cos) = fmath::sin_cos(0.5 * angle);
            let on = |v: Vec3| v + axis.as_vec().cross(v) * (sin / cos);
            Place {
                at: centre + on(self.start.at - centre),
                ex: on(self.start.ex),
                ey: on(self.start.ey),
                rigid: false,
            }
        });
        [Some(self.start), apex, Some(self.end)]
            .into_iter()
            .flatten()
    }

    /// The stretch's least and most by `extent`, a section's.
    fn span(&self, extent: impl Fn(&Place) -> (f64, f64)) -> (f64, f64) {
        self.sections()
            .map(|p| extent(&p))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |a, b| {
                (a.0.min(b.0), a.1.max(b.1))
            })
    }

    fn bounds(&self, drawn: &Drawn<'_>) -> Option<Extent3d> {
        let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z].map(|d| self.span(|p| drawn.bound(p, d)));
        Extent3d::from_corners(Point3::new(x.0, y.0, z.0), Point3::new(x.1, y.1, z.1))
    }

    fn chord(&self) -> [Point3; 2] {
        [self.start.at, self.end.at]
    }

    /// How far the hulls of `self` and `other` are apart along the unit `d`, below nothing
    /// where they overlap there, each section read by `extent`.
    fn gap(&self, other: &Self, extent: impl Fn(&Place) -> (f64, f64)) -> f64 {
        let (a, b) = (self.span(&extent), other.span(&extent));
        (b.0 - a.1).max(a.0 - b.1)
    }

    /// The directions the hulls are read along: the planes of the four end sections (a piece
    /// lies on one side of its own, and most often so does all the path goes on to), the line
    /// between the two centre lines' nearest points, the line square to both, and the axes of
    /// the two first sections (a rectangle's own sides, most often).
    fn directions(&self, other: &Self) -> impl Iterator<Item = Vec3> {
        let ends = [&self.end, &other.start, &self.start, &other.end].map(|p| p.ex.cross(p.ey));
        // perf: read only for the pairs the ends' planes do not part
        let between = || {
            let [p, q] = nearest(self.chord(), other.chord());
            [
                q - p,
                (self.end.at - self.start.at).cross(other.end.at - other.start.at),
                self.start.ex,
                self.start.ey,
                other.start.ex,
                other.start.ey,
            ]
        };
        ends.into_iter()
            .chain(core::iter::once_with(between).flatten())
            .filter_map(|d| d.normalized().map(UnitVec3::as_vec))
    }

    /// Whether the hulls of `self` and `other` are apart by at least `gap` along one of
    /// [`Self::directions`].
    fn apart(&self, other: &Self, drawn: &Drawn<'_>, gap: f64) -> bool {
        // perf: the profile's box settles most pairs without a look at its segments
        self.directions(other).any(|d| {
            self.gap(other, |p| drawn.bound(p, d)) >= gap
                || self.gap(other, |p| drawn.along(p, d)) >= gap
        })
    }
}

/// Whether `a` and `b` are apart by at least `gap`, by their hulls or, where one is an arc, by
/// the hulls of its halves in turn, up to [`HALVINGS`].
fn parted(a: &Stretch, b: &Stretch, drawn: &Drawn<'_>, gap: f64) -> bool {
    let mut left = vec![(*a, *b)];
    let mut read = 0;
    while let Some((a, b)) = left.pop() {
        read += 1;
        if a.apart(&b, drawn, gap) {
            continue;
        }
        if read + left.len() >= HALVINGS {
            return false;
        }
        // the arc that turns more, its hull the rounder
        let angle = |s: &Stretch| s.turn.map_or(0.0, |(_, _, angle)| angle);
        let halved = if angle(&a) >= angle(&b) {
            a.halves().map(|h| h.map(|half| (half, b)))
        } else {
            b.halves().map(|h| h.map(|half| (a, half)))
        };
        match halved {
            Some(h) => left.extend(h),
            None => return false,
        }
    }
    true
}

/// The mitre planes a run is cut at past its two ends, each a point and the unit normal: the
/// run's first and last pieces go on straight to them.
pub(in crate::sweep) type CutAt = [Option<(Point3, Vec3)>; 2];

/// `path`'s pieces as stretches in path order, the section `drawn` in the axes `x, y` at the
/// path's start carried by `stations` (one at each piece's start and one at the end), the run
/// going on to the planes `cut`. None for a path with a helix, which has no such walls.
fn stretches(
    path: &Path,
    (x, y): (Vec3, Vec3),
    stations: &[Station],
    closed: bool,
    cut: CutAt,
) -> Result<Vec<Stretch>, MakeError> {
    let missing = || MakeError::Defect(Defect::Interval);
    let joints: Vec<(Piece, bool)> = path.joints().map(|(p, _, c)| (*p, c.is_some())).collect();
    let n = joints.len();
    let mut ends = Vec::with_capacity(n);
    for (piece, _) in &joints {
        let Some((from, to)) = piece.tangents() else {
            return Ok(Vec::new());
        };
        ends.push((from.as_vec(), to.as_vec()));
    }
    // the mitre plane's normal at piece `k`'s start (`n`: the path's end)
    let mitre = |k: usize| -> Result<Option<Vec3>, MakeError> {
        let corner = joints.get(k).is_some_and(|j| j.1);
        let closing = closed && (k == 0 || k == n);
        let (Some(into), Some(out)) = (
            ends.get(if k == 0 { n - 1 } else { k - 1 }),
            ends.get(if k == n { 0 } else { k }),
        ) else {
            return Err(missing());
        };
        let turns = corner || (closing && (out.0 - into.1).length() > G1_TANGENTS);
        turns.then(|| bisector(into.1, out.0)).transpose()
    };
    let mut out = Vec::with_capacity(n + 2);
    for (k, &(piece, _)) in joints.iter().enumerate() {
        let (Some(s), Some(&(from, to))) = (stations.get(k), ends.get(k)) else {
            return Err(missing());
        };
        let start = Place::station(s, x, y);
        if let (0, Some((at, normal))) = (k, cut[0]) {
            out.push(Stretch::straight(
                k,
                Place::onto(&start, from, at, normal),
                start,
            ));
        }
        match piece {
            Piece::Line { from: a, to: b } => {
                let end = Place {
                    at: start.at + (b - a),
                    ..start
                };
                let on = |place: Place, at: Point3, normal: Option<Vec3>| {
                    normal.map_or(place, |n| Place::onto(&place, from, at, n))
                };
                out.push(Stretch::straight(
                    k,
                    on(start, a, mitre(k)?),
                    on(end, b, mitre(k + 1)?),
                ));
            }
            Piece::Arc {
                centre,
                axis,
                angle,
                ..
            } => {
                let mut parts = 1_u32;
                while angle > PART_TURN * f64::from(parts) && parts < 4 {
                    parts += 1;
                }
                let mut at = start;
                for _ in 0..parts {
                    let part = Stretch::arc(k, at, centre, axis, angle / f64::from(parts));
                    at = part.end;
                    out.push(part);
                }
            }
            Piece::Helix { .. } => return Ok(Vec::new()),
        }
        if let (true, Some((at, normal)), Some(&last)) = (k + 1 == n, cut[1], out.last()) {
            out.push(Stretch::straight(
                k,
                last.end,
                Place::onto(&last.end, to, at, normal),
            ));
        }
    }
    Ok(out)
}

/// Where a path comes back near itself: its pieces as stretches, and the pairs of them, neither
/// one piece's nor next to each other along the path, whose boxes meet.
pub(in crate::sweep) struct Back<'s> {
    drawn: Drawn<'s>,
    stretches: Vec<Stretch>,
    pairs: Vec<(usize, usize)>,
    zone: f64,
}

impl<'s> Back<'s> {
    /// Of `path`, the profile's outer loop `segments` drawn in the axes `axes` at its start. A
    /// run cut at its ends goes on to the planes `cut`.
    ///
    /// # Errors
    ///
    /// A [`Defect`] when a station does not place or a corner has no bisector.
    pub(in crate::sweep) fn of(
        segments: &'s [Segment],
        axes: (Vec3, Vec3),
        (path, closed): (&Path, bool),
        cut: CutAt,
        zone: f64,
    ) -> Result<Self, MakeError> {
        let drawn = Drawn::new(segments);
        // a path of one piece comes back to no other
        let stretches = if path.joints().nth(1).is_some() {
            stretches(path, axes, &joint_stations(path)?, closed, cut)?
        } else {
            Vec::new()
        };
        let n = stretches.len();
        // a stretch with no box (a number not finite) is left to the walls' own tests
        let (of, boxes): (Vec<usize>, Vec<Extent3d>) = stretches
            .iter()
            .enumerate()
            .filter_map(|(i, s)| Some((i, s.bounds(&drawn)?)))
            .unzip();
        let piece = |i: usize| stretches.get(i).map(|s| s.piece);
        let mut pairs: Vec<(usize, usize)> = BoxTree::new(&boxes)
            .self_pairs(zone)
            .into_iter()
            .filter_map(|(i, j)| Some((*of.get(i)?, *of.get(j)?)))
            .filter(|&(i, j)| j - i > 1 && !(closed && i == 0 && j + 1 == n))
            .filter(|&(i, j)| piece(i) != piece(j))
            .collect();
        pairs.sort_unstable();
        Ok(Self {
            drawn,
            stretches,
            pairs,
            zone,
        })
    }

    /// The pairs whose hulls are not shown apart by at least `gap`, in path order.
    fn near(&self, gap: f64) -> impl Iterator<Item = (&Stretch, &Stretch)> {
        self.pairs
            .iter()
            .filter_map(|&(i, j)| Some((self.stretches.get(i)?, self.stretches.get(j)?)))
            .filter(move |(a, b)| !parted(a, b, &self.drawn, gap))
    }

    /// [`Refusal::PiecesMeet`] where the faces of two pieces are proved to cross in `body`: the
    /// first such two along the path, at the point of their crossing deepest inside the faces.
    /// `faces` gives a piece's walls, and at the path's end its end face too.
    ///
    /// # Errors
    ///
    /// [`Refusal::PiecesMeet`]; [`MakeError::Stopped`] when the caller stopped.
    pub(in crate::sweep) fn crossed(
        &self,
        body: &Brep,
        faces: impl Fn(usize) -> Vec<FaceId>,
        cx: &mut Cx<'_>,
    ) -> Result<(), MakeError> {
        let mut budget = cx.budget();
        let mut last = None;
        for (a, b) in self.near(-self.zone) {
            let pieces = (a.piece, b.piece);
            // two arcs come near with several of their parts
            if last.replace(pieces) == Some(pieces) {
                continue;
            }
            let (of_a, of_b) = (faces(a.piece), faces(b.piece));
            // collinear pieces swept as one line name the same walls
            let asked: Vec<(FaceId, FaceId)> = of_a
                .iter()
                .flat_map(|&f| of_b.iter().map(move |&g| (f.min(g), f.max(g))))
                .filter(|(f, g)| f != g)
                .collect();
            let work = PAIR_WORK.saturating_mul(asked.len() as u64);
            let mut share = Budget::new(work.min(budget.remaining()));
            let found = scx_check::faces_cross_pairs(body, &asked, &mut share, cx.stop);
            let spent = share.used().min(share.limit());
            budget.record(spent);
            cx.scratch.note_charged(spent);
            let found = match found {
                Ok((found, _)) => found,
                Err(CheckError::Cancelled) => return Err(MakeError::Stopped(Stopped)),
                // the budget ran out: undecided, as a pair of walls the test cannot settle is
                Err(_) => continue,
            };
            let deepest = found
                .iter()
                .filter_map(|f| match *f {
                    Finding::FacesCross { witness, depth, .. } => Some((depth.lower(), witness)),
                    _ => None,
                })
                .reduce(|p, q| if q.0 > p.0 { q } else { p });
            if let Some((_, at)) = deepest {
                return Err(MakeError::Refused(meet(pieces, at)));
            }
        }
        Ok(())
    }

    /// The first two pieces `between` takes whose hulls touch: apart by no more than the
    /// resolution along the direction that parts them most, and overlapping by no more. As
    /// [`Refusal::PiecesMeet`], its place between the two where they touch; `None` where no two
    /// do.
    pub(in crate::sweep) fn touching(
        &self,
        between: impl Fn(usize, usize) -> bool,
    ) -> Option<Refusal> {
        self.near(self.zone)
            .filter(|(a, b)| between(a.piece, b.piece))
            .find_map(|(a, b)| {
                let along = |s: &Stretch, d: Vec3| s.span(|p| self.drawn.along(p, d));
                let (gap, d) = a
                    .directions(b)
                    .map(|d| (a.gap(b, |p| self.drawn.along(p, d)), d))
                    .max_by(|p, q| p.0.total_cmp(&q.0))?;
                if gap.abs() > self.zone {
                    return None;
                }
                // the plane between the two hulls, and on it the point beside the middle of
                // the two centre lines' nearest points
                let [p, q] = nearest(a.chord(), b.chord());
                let middle = p + (q - p) * 0.5;
                let (of_a, of_b) = (along(a, d), along(b, d));
                let level = if of_b.0 - of_a.1 >= of_a.0 - of_b.1 {
                    0.5 * (of_a.1 + of_b.0)
                } else {
                    0.5 * (of_a.0 + of_b.1)
                };
                let at = middle + d * (level - (middle - Point3::ORIGIN).dot(d));
                Some(meet((a.piece, b.piece), at))
            })
    }
}
