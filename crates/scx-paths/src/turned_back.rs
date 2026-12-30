// Written for solidcorex. Apache-2.0.
//! Whether the walls of a profile leaning on a planar path keep clear of each other where the
//! path bends tighter than the profile reaches, so that its sections turn back (PF6369).
//!
//! A profile square to its path folds there: a point past the bend's centre stops and runs
//! back along its own track. A leaning profile's points slide sideways as their sections turn
//! back, so their tracks may stay clear of themselves and of each other. Its walls then bound a
//! solid of the carried volume, though the sections sweep a sliver past the walls.
//!
//! On a path in one plane of unit normal `B` the profile turns about `B` with the tangent `T`.
//! A profile point keeps its height `y` along `B` and its offset `w = (wx, wy)` from the path
//! along `T` and `N = B x T`: its track is `p(s) + wx T + wy N`. Its velocity per unit of path
//! has the parts `1 - kappa wy` along `T` and `kappa wx` along `N`. Two walls meet only at one
//! height. Offsets of one height lie on a line across the path, and two outline points at one
//! height and one place on the path are apart. So [`clear`] proves every pair of outline
//! parts, each over a stretch of the path, apart by one of:
//!
//! - their heights differ;
//! - boxes about their tracks lie more than the zone apart;
//! - one of them crosses every section of the stretch holding both the same way (a point then
//!   meets each section once, at its own place);
//! - the two are one stretch of outline whose height only rises or only falls, so points of
//!   one height are one point, and the track's direction over the stretch holding both stays
//!   within a half turn: it advances along some direction and never comes back.
//!
//! A path taken as lying in a plane may leave it by the rounding of its coordinates
//! (`bend::one_plane`), which far from the origin is more than the zone. So nothing above is
//! read as exact: [`Leaves`] bounds how far a carried point is from where the flat motion puts
//! it, and [`Part::strays`] how far its velocity is, and every comparison allows for them. The
//! heights differ by more than the first. A section is crossed, or a direction kept, by the
//! flat velocity widened by the second. On a stretch of outline whose height only rises, two
//! points that come to one place lie as far apart as the leftover climb between their
//! sections, times the most the outline runs for its rise: the track must gain more than that.
//! A joint the path takes as smooth is one here too: its step is within the zone.
//!
//! A path that closes smoothly on its start is a ring: it has no end sections, and two of its
//! parts are held by a stretch of it either way round, so the last two proofs are asked of both.
//! A profile square to the path is a leaning one whose offsets lie on `N` alone, and it is
//! held here where it reaches past a bend's radius another way than towards the bend's centre
//! (PF11780): out from it a path that comes round again may run into its own walls.
//!
//! Where no section turns back, all of that is asked first of the strip the sections sweep in the
//! path's plane (`Walls::strip_clear`): a strip that covers no place twice keeps the walls of
//! every outline in it apart, the end sections too, whatever their heights.
//!
//! What none of them settles is halved. Each end's section is held clear of the walls the same
//! way, and of the other end's. Every quantity is an interval over the whole part, so no
//! sample decides. What stays unsettled at the least part, or past [`MOST_PAIRS`], is not
//! proved clear, and the sweep is refused as undecided. All of it is charged to the
//! operation's budget and polls its stop, which end the operation, not the question.
//!
//! That two walls do meet is shown by bounds too (`Walls::meets`). Take a stretch `Q` of the
//! outline higher within than at both its ends (or lower). At every height just under its top
//! it has two points, one either side of the top; the points of the section between them lie
//! in the box about `Q`. Let every offset in that box cross the section at the path's start
//! forwards and the section at a tight place backwards (`Q` is narrowed round its top until
//! they do or cannot). Then the strip those points sweep
//! between the two sections keeps its sense at the one and turns it at the other. Were the two
//! tracks and the strip's two ends one simple closed curve, the strip would cover its inside
//! with one sense, so they are not: a track meets the other, or itself, or an end. The ends
//! shrink to a point as the height nears the top (or the top is flat, and its own wall is
//! folded over itself), so walls meet. It is read only where the path leaves its plane by less
//! than the zone, so that the walls meet to the resolution.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_curve::{Curve, Curve2, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::bend::curve_of;
use crate::space_path::PathSeg;

/// The most pairs of parts looked at before the walls are given up as not proved clear.
const MOST_PAIRS: u64 = 200_000;
/// The most halvings of a part.
const MOST_HALVINGS: u32 = 40;
/// The outline is halved to this part of the profile's extent before the path is: outline
/// parts tell apart by their heights, while two halves of a path stretch still ask for its hull.
/// Under it the wider of the two in space is halved ([`Walls::outline_first`]).
const FINE_OUTLINE: f64 = 1.0 / 64.0;
/// The equal parts of each path piece whose tangent and curvature are enclosed once.
const PARTS: u32 = 16;
/// The equal steps each side of the outline is read in ([`Walls::meets`], [`Walls::along`]).
const OUTLINE_STEPS: u32 = 128;
/// The slack kept on every angle compared (radians), far over its rounding.
const ANGLE_SLACK: f64 = 1e-9;

/// A stretch of the path: `lo` to `hi` counted in pieces, with its place, its tangent's angle
/// from the start tangent and its curvature, about the plane's normal.
#[derive(Clone, Copy)]
struct Part {
    lo: f64,
    hi: f64,
    at: [Ivl; 2],
    turn: Ivl,
    bend: Ivl,
    /// Its height over the start, along the plane's normal: 0 for a path in the plane.
    rise: Ivl,
    /// The most its tangent climbs out of the plane, per unit along it, and the most that
    /// changes per unit.
    lift: f64,
    climb: f64,
    /// The most the tangent turns in it, whichever way.
    round: f64,
}

impl Part {
    /// How far the velocity of a carried point, per unit of path along the plane, may be from
    /// the flat motion's. The tangent `T` adds its `lift`; the frame turns at `T x T'`, which is
    /// within `bend lift + climb` of the flat `bend B`, on an arm that is within the tilt of
    /// the flat one.
    fn strays(&self, by: &Leaves) -> f64 {
        let bend = self.bend.mag();
        (self.lift + by.arm * (bend * (self.lift + by.tilt) + self.climb)) * (1.0 + gamma(16))
    }
}

/// How far the carried profile may be from its flat motion, which turns it about the plane's
/// normal `B` and keeps its heights, on a path that leaves the plane.
///
/// Let the tangent climb out of the plane by an angle at most `e`. The least turn that takes
/// the flat tangent to it is at most `e`, there and at the start. Followed by it, the flat
/// frame carries the tangent as the path's own frame does, and turns about it at `sin e` or
/// less per unit of the flat tangent's turn, where the path's does not turn. So the two frames
/// differ by at most `tilt = e (2 + turn)`, `turn` the tangent's whole turn.
#[derive(Debug, Clone, Copy, Default)]
struct Leaves {
    /// The most between the two frames, as an angle.
    tilt: f64,
    /// The profile's farthest point from the path's start.
    arm: f64,
    /// The most the heights of two carried points differ from their heights in the profile.
    height: f64,
    /// The most two carried points move along the plane from where the flat motion puts them.
    side: f64,
}

/// A part of the outline: a stretch of one segment's curve.
#[derive(Clone, Copy, PartialEq)]
struct Cell {
    side: usize,
    lo: f64,
    hi: f64,
}

/// What a cell encloses: its offsets from the path, its height and its height's slope.
#[derive(Clone, Copy)]
struct Held {
    w: [Ivl; 2],
    y: Ivl,
    slope: Ivl,
    /// The most the curve runs for its height's change, where its height keeps changing.
    grade: f64,
}

/// One segment of the outline.
struct Side {
    curve: Curve2,
    lo: f64,
    hi: f64,
    /// Whether the curve runs as the loop does.
    ahead: bool,
    /// The side that follows it: an open chain's last has none.
    next: Option<usize>,
}

/// A free-form piece of the path as a curve, moved by `-from`.
struct Span {
    curve: Curve,
    from: Vec3,
    /// The most a control point is rounded by the move, and the degree.
    pad: f64,
    degree: u32,
}

impl Span {
    /// The piece moved to the path's start where its weights are all 1: its coordinates' own
    /// size is then not in its enclosures.
    fn new(ctrl: &[[f64; 4]], p0: Point3) -> Option<Self> {
        let degree = u32::try_from(ctrl.len().checked_sub(1)?).ok()?;
        if ctrl.iter().any(|&[.., w]| w != 1.0) {
            return Some(Self {
                curve: curve_of(ctrl)?,
                from: p0 - Point3::ORIGIN,
                pad: 0.0,
                degree,
            });
        }
        let moved: Vec<[f64; 4]> = ctrl
            .iter()
            .map(|&[x, y, z, w]| [x - p0.x, y - p0.y, z - p0.z, w])
            .collect();
        let size = moved
            .iter()
            .flat_map(|&[x, y, z, _]| [x.abs(), y.abs(), z.abs()])
            .fold(0.0, f64::max);
        Some(Self {
            curve: curve_of(&moved)?,
            from: Vec3::ZERO,
            pad: gamma(4) * size,
            degree,
        })
    }
}

/// Why the walls were not read to an end.
enum Halt {
    /// Something has no enclosure, or there are too many pairs: undecided.
    Unread,
    /// The operation's budget ran out or its caller stopped it.
    Ended(PropertyError),
}

/// The operation's budget and stop.
struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The pairs looked at.
    seen: u64,
}

impl Work<'_> {
    fn charge(&mut self, units: usize) -> Result<(), Halt> {
        self.budget
            .charge(units as u64)
            .map_err(|e| Halt::Ended(PropertyError::Exhausted(e)))?;
        self.stop
            .check()
            .map_err(|_| Halt::Ended(PropertyError::Stopped))
    }

    /// One pair more, of `units`.
    fn pair(&mut self, units: usize) -> Result<(), Halt> {
        self.charge(units)?;
        self.seen += 1;
        if self.seen > MOST_PAIRS {
            return Err(Halt::Unread);
        }
        Ok(())
    }
}

struct Walls {
    segs: Vec<PathSeg>,
    spans: Vec<Option<Span>>,
    parts: Vec<Part>,
    sides: Vec<Side>,
    /// The start's place, the start tangent `U`, `B x U` and `B`.
    p0: Point3,
    axes: [Vec3; 3],
    /// A profile point's offset and height: `at + x ex + y ey`, each along the axes.
    at: [f64; 3],
    ex: [f64; 3],
    ey: [f64; 3],
    /// The angle from the tangent to the section's normal, turned to face along the path.
    lean: f64,
    /// The part of the section's normal in the path's plane.
    across: f64,
    leaves: Leaves,
    zone: f64,
    /// Whether the path closes on its start: it has no end sections, and a stretch may run on
    /// over the join.
    ring: bool,
}

/// What [`clear`] found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Standing {
    /// No two walls meet, proved.
    Clear,
    /// Two walls meet away from their common edge, proved.
    Crosses,
    /// Neither shown: the two places on the path, a piece and its parameter each, whose parts
    /// were not told apart; `None` where the search did not come to an end.
    Undecided(Option<[(usize, f64); 2]>),
}

fn sum(a: Ivl, b: f64) -> Ivl {
    a + Ivl::from(b)
}

/// The angles of the vectors in the box `x` by `y`; `None` where it holds the zero vector or
/// is too wide to tell.
fn angle(x: Ivl, y: Ivl) -> Option<Ivl> {
    let (mx, my) = (Ivl::from(x.mid()), Ivl::from(y.mid()));
    let (along, across) = (x * mx + y * my, y * mx - x * my);
    if !along.is_positive() || !along.is_finite() || !across.is_finite() {
        return None;
    }
    let least = fmath::atan2(across.lo, if across.lo < 0.0 { along.lo } else { along.hi });
    let most = fmath::atan2(across.hi, if across.hi > 0.0 { along.lo } else { along.hi });
    let mid = fmath::atan2(y.mid(), x.mid());
    Some(Ivl::new(
        mid + least - ANGLE_SLACK,
        mid + most + ANGLE_SLACK,
    ))
}

/// `a` by the whole turns that bring it nearest `to`.
fn lifted(a: Ivl, to: f64) -> Ivl {
    let turns = ((to - a.mid()) / TAU).round() * TAU;
    Ivl::new(a.lo + turns - ANGLE_SLACK, a.hi + turns + ANGLE_SLACK)
}

/// The cosine and the sine over the angles `a`.
fn turned(a: Ivl) -> [Ivl; 2] {
    let (mid, half) = (a.mid(), 0.5 * (a.hi - a.lo) + ANGLE_SLACK);
    let about = |v: f64| Ivl::new((v - half).max(-1.0), (v + half).min(1.0));
    [about(fmath::cos(mid)), about(fmath::sin(mid))]
}

fn widened(a: Ivl, by: f64) -> Ivl {
    Ivl::checked(a.lo - by, a.hi + by)
}

/// The vector `d` along `x`.
fn read(x: Vec3, [dx, dy, dz]: [Ivl; 3]) -> Ivl {
    dx * Ivl::from(x.x) + dy * Ivl::from(x.y) + dz * Ivl::from(x.z)
}

fn apart(a: [Ivl; 2], b: [Ivl; 2], by: f64) -> bool {
    let [ax, ay] = a;
    let [bx, by_] = b;
    let gap = |p: Ivl, q: Ivl| (q.lo - p.hi).max(p.lo - q.hi);
    gap(ax, bx).max(gap(ay, by_)) > by
}

impl Walls {
    fn new(
        segs: &[PathSeg],
        (loops, closed): (&[&[Segment]], bool),
        plane: &Frame,
        normal: Vec3,
        (p0, t0): (Point3, Vec3),
        (zone, ring): (f64, bool),
        work: &mut Work<'_>,
    ) -> Result<Self, Halt> {
        // each side with itself and every other: more than the search takes is not begun
        let count: usize = loops.iter().map(|l| l.len()).sum();
        work.charge(count)?;
        if (count as u64).saturating_mul(count as u64 + 1) / 2 > MOST_PAIRS {
            return Err(Halt::Unread);
        }
        work.charge(segs.len())?;
        let along = (t0 - normal * normal.dot(t0))
            .normalized()
            .ok_or(Halt::Unread)?
            .as_vec();
        let axes = [along, normal.cross(along), normal];
        let read = |v: Vec3| axes.map(|a| a.dot(v));
        let n = read(plane.z().as_vec());
        let [nu, nv, _] = if n[0] < 0.0 { n.map(|c| -c) } else { n };
        let mut sides: Vec<Side> = Vec::new();
        for chain in loops {
            let first = sides.len();
            for (i, s) in chain.iter().enumerate() {
                let (curve, over) = s.to_curve().map_err(|_| Halt::Unread)?;
                let from = curve.point(over.min());
                let ahead = from.distance(s.start()) <= from.distance(s.end());
                let next = if i + 1 < chain.len() {
                    Some(first + i + 1)
                } else {
                    closed.then_some(first)
                };
                sides.push(Side {
                    curve,
                    lo: over.min(),
                    hi: over.max(),
                    ahead,
                    next,
                });
            }
        }
        let mut walls = Self {
            segs: segs.to_vec(),
            spans: segs
                .iter()
                .map(|s| match s {
                    PathSeg::Bezier(b) => Span::new(b.ctrl(), p0),
                    _ => None,
                })
                .collect(),
            parts: Vec::new(),
            sides,
            p0,
            axes,
            at: read(plane.origin() - p0),
            ex: read(plane.x().as_vec()),
            ey: read(plane.y().as_vec()),
            lean: fmath::atan2(nv, nu),
            across: fmath::hypot(nu, nv) * (1.0 - gamma(16)),
            leaves: Leaves::default(),
            zone,
            ring,
        };
        let mut near = 0.0;
        for piece in 0..segs.len() {
            // a free-form piece's enclosure is charged by its degree, as a curve's search is
            let degree = walls
                .spans
                .get(piece)
                .and_then(Option::as_ref)
                .map_or(0, |s| s.degree as usize);
            for k in 0..PARTS {
                work.charge(((degree + 1) * (degree + 1)).div_ceil(16))?;
                let at = |k: u32| piece as f64 + f64::from(k) / f64::from(PARTS);
                let part = walls.part(at(k), at(k + 1), near).ok_or(Halt::Unread)?;
                near = part.turn.mid();
                walls.parts.push(part);
            }
        }
        walls.leaves = walls.leaving().ok_or(Halt::Unread)?;
        Ok(walls)
    }

    /// How far the path's leaving its plane may move the carried profile ([`Leaves`]).
    fn leaving(&self) -> Option<Leaves> {
        let mut arm = 0.0_f64;
        for side in 0..self.sides.len() {
            let h = self.held(self.whole(side)?)?;
            let [x, y] = h.w;
            let far = (x.square() + y.square() + h.y.square()).sqrt();
            arm = arm.max(far.hi);
        }
        let (mut lift, mut round) = (0.0_f64, 0.0_f64);
        let mut rise: Option<Ivl> = None;
        for p in &self.parts {
            lift = lift.max(p.lift);
            round += p.round;
            rise = Some(rise.map_or(p.rise, |r| r.hull(p.rise)));
        }
        // the step at each joint, under the hull of the tangents either side of it
        for (a, b) in self.parts.iter().zip(self.parts.iter().skip(1)) {
            if b.lo.fract() == 0.0 {
                let both = a.turn.hull(b.turn);
                round += both.hi - both.lo;
            }
        }
        // and at a ring's own join
        if let (true, Some(a), Some(b)) = (self.ring, self.parts.last(), self.parts.first()) {
            let both = a.turn.hull(sum(b.turn, self.whole_turns()?));
            round += both.hi - both.lo;
        }
        let rise = rise?;
        let tilt = lift * (2.0 + round) * (1.0 + gamma(64));
        let side = 2.0 * tilt * arm * (1.0 + gamma(8));
        let height = (rise.hi - rise.lo + side) * (1.0 + gamma(8));
        (tilt < 0.5 && height.is_finite()).then_some(Leaves {
            tilt,
            arm,
            height,
            side,
        })
    }

    /// The whole of a side.
    fn whole(&self, side: usize) -> Option<Cell> {
        let s = self.sides.get(side)?;
        Some(Cell {
            side,
            lo: s.lo,
            hi: s.hi,
        })
    }

    /// The units a pair is charged: its stretches are looked for among all the path's parts, as
    /// many as they have been read in ([`Self::read_until_forward`]).
    fn unit(&self) -> usize {
        1 + self.segs.len().max(self.parts.len())
    }

    /// The path over `lo` to `hi`, within one piece, its tangent's angle lifted near `near`.
    fn part(&self, lo: f64, hi: f64, near: f64) -> Option<Part> {
        let piece = (lo.floor() as usize).min(self.segs.len().checked_sub(1)?);
        let (a, b) = (lo - piece as f64, hi - piece as f64);
        let [u, v, n] = self.axes;
        let spot = |p: Point3| {
            let d = p - self.p0;
            [d.dot(u), d.dot(v)]
        };
        let (at, turn, bend, [rise, lift, climb, round]) = match *self.segs.get(piece)? {
            PathSeg::Line { a: from, b: to } => {
                let d = to - from;
                let (p, q) = (spot(from.lerp(to, a)), spot(from.lerp(to, b)));
                let over = |i: usize| -> Option<Ivl> {
                    let (p, q) = (*p.get(i)?, *q.get(i)?);
                    Some(Ivl::checked(p.min(q), p.max(q)))
                };
                let turn = angle(Ivl::from(d.dot(u)), Ivl::from(d.dot(v)))?;
                let d = [(from.x, to.x), (from.y, to.y), (from.z, to.z)]
                    .map(|(p, q)| Ivl::from(q) - Ivl::from(p));
                let run = (read(u, d).square() + read(v, d).square()).sqrt();
                let up = |p: Point3, x: f64| {
                    let d = [(self.p0.x, p.x), (self.p0.y, p.y), (self.p0.z, p.z)]
                        .map(|(p, q)| Ivl::from(q) - Ivl::from(p));
                    read(n, d) * Ivl::from(x)
                };
                let height = |x: f64| up(from, 1.0 - x) + up(to, x);
                (
                    [over(0)?, over(1)?],
                    turn,
                    Ivl::from(0.0),
                    [
                        height(a).hull(height(b)),
                        read(n, d) / run,
                        Ivl::from(0.0),
                        Ivl::from(0.0),
                    ],
                )
            }
            PathSeg::Arc {
                a: from,
                centre,
                axis,
                angle: sweep,
            } => {
                let sweep = if axis.dot(n) < 0.0 { -sweep } else { sweep };
                let [cu, cv] = spot(centre);
                let d = from - centre;
                let radius = fmath::hypot(d.dot(u), d.dot(v));
                let start = fmath::atan2(d.dot(v), d.dot(u));
                let (e, f) = (start + sweep * a, start + sweep * b);
                let round = Ivl::new(e.min(f) - ANGLE_SLACK, e.max(f) + ANGLE_SLACK);
                let r = Ivl::checked(radius, radius);
                let [c, s] = turned(round);
                let quarter = if sweep < 0.0 { -FRAC_PI_2 } else { FRAC_PI_2 };
                let bend = Ivl::from(1.0) / r;
                let bend = if sweep < 0.0 {
                    Ivl::new(-bend.hi, -bend.lo)
                } else {
                    bend
                };
                // the arc's plane, tilted off the path's by the rounding of its axis
                let tilt = 2.0 * axis.cross(n).length() / axis.length() + gamma(16);
                (
                    [sum(r * c, cu), sum(r * s, cv)],
                    sum(round, quarter),
                    bend,
                    [
                        widened(
                            Ivl::from(n.dot(from - self.p0)),
                            2.0 * tilt * radius + gamma(8) * (from - self.p0).length(),
                        ),
                        Ivl::from(tilt),
                        Ivl::from(2.0 * tilt / radius),
                        Ivl::from(sweep.abs() * (b - a) * (1.0 + gamma(8))),
                    ],
                )
            }
            PathSeg::Bezier(_) => {
                let span = self.spans.get(piece)?.as_ref()?;
                // the second derivative centred on the third: its plain hull is the whole span's,
                // which reads a bend's tightest curvature all along the span
                let jet = span.curve.enclose_jet2_hull_centred(Ivl::new(a, b));
                let p = [
                    sum(jet.point.x, -span.from.x),
                    sum(jet.point.y, -span.from.y),
                    sum(jet.point.z, -span.from.z),
                ]
                .map(|x| widened(x, span.pad));
                // a derivative is the control points' differences, times the degree each time
                let once = 2.0 * f64::from(span.degree);
                let [d1, d2] = jet.d.map(|d| [d.x, d.y, d.z]);
                let d1 = d1.map(|x| widened(x, once * span.pad));
                let d2 = d2.map(|x| widened(x, once * once * span.pad));
                let (x1, y1, z1) = (read(u, d1), read(v, d1), read(n, d1));
                let (x2, y2, z2) = (read(u, d2), read(v, d2), read(n, d2));
                let square = x1.square() + y1.square();
                let speed = square.sqrt();
                if !speed.is_positive() {
                    return None;
                }
                let bend = (x1 * y2 - y1 * x2) / (speed * speed * speed);
                (
                    [read(u, p), read(v, p)],
                    angle(x1, y1)?,
                    bend,
                    [
                        read(n, p),
                        z1 / speed,
                        (z2 * square - z1 * (x1 * x2 + y1 * y2)) / (square * square),
                        bend * speed * Ivl::checked(b - a, b - a),
                    ],
                )
            }
            PathSeg::Helix { .. } => return None,
        };
        let read = [bend, rise, lift, climb, round];
        read.iter().all(|x| x.is_finite()).then_some(Part {
            lo,
            hi,
            at,
            turn: lifted(turn, near),
            bend,
            rise,
            lift: lift.mag(),
            climb: climb.mag(),
            round: round.mag(),
        })
    }

    /// The parts that cover the path from `lo` to `hi`.
    fn over(&self, lo: f64, hi: f64) -> Option<Vec<Part>> {
        let mut out = Vec::new();
        for p in &self.parts {
            let (a, b) = (lo.max(p.lo), hi.min(p.hi));
            if a == p.lo && b == p.hi {
                out.push(*p);
            } else if a < b || (a == b && lo == hi && out.is_empty()) {
                out.push(self.part_in(a, b, p)?);
            }
        }
        (!out.is_empty()).then_some(out)
    }

    /// The parts that cover a ring from `from` on over the join to `to`: the tangent's angle
    /// runs on by [`Self::whole_turns`].
    fn over_join(&self, from: f64, to: f64) -> Option<Vec<Part>> {
        let mut out = self.over(from, self.segs.len() as f64)?;
        let on = self.whole_turns()?;
        out.extend(self.over(0.0, to)?.into_iter().map(|p| Part {
            turn: sum(p.turn, on),
            ..p
        }));
        Some(out)
    }

    /// How far the tangent of a ring has turned when it is back at its start.
    fn whole_turns(&self) -> Option<f64> {
        let (first, last) = (self.parts.first()?, self.parts.last()?);
        Some(((last.turn.mid() - first.turn.mid()) / TAU).round() * TAU)
    }

    /// The path over `a` to `b` within `p`; a point at a piece's end is read on that piece.
    fn part_in(&self, a: f64, b: f64, p: &Part) -> Option<Part> {
        if a < b {
            return self.part(a, b, p.turn.mid());
        }
        // a point: the enclosures want a width
        let width = 1e-9;
        let (from, to) = if a - width >= p.lo {
            (a - width, a)
        } else {
            (a, a + width)
        };
        self.part(from, to, p.turn.mid())
    }

    fn held(&self, c: Cell) -> Option<Held> {
        let side = self.sides.get(c.side)?;
        let jet = side.curve.enclose_jet_over(c.lo, c.hi);
        let [d] = jet.d;
        let read = |i: usize, x: Ivl, y: Ivl, from: bool| -> Option<Ivl> {
            let r = x * Ivl::from(*self.ex.get(i)?) + y * Ivl::from(*self.ey.get(i)?);
            Some(if from { sum(r, *self.at.get(i)?) } else { r })
        };
        let (x, y) = (jet.point.x, jet.point.y);
        let slope = read(2, d.x, d.y, false)?;
        let speed = (d.x.square() + d.y.square()).sqrt();
        Some(Held {
            w: [read(0, x, y, true)?, read(1, x, y, true)?],
            y: read(2, x, y, true)?,
            slope,
            grade: speed.hi / slope.mig() * (1.0 + gamma(16)),
        })
    }

    /// The outline from `a` to `b` where they are one stretch of it whose height only rises or
    /// only falls, and the most it runs for its height's change there.
    fn one_way_up(&self, a: Cell, b: Cell) -> Option<([Ivl; 2], f64)> {
        let steady = |h: &Held| h.slope.lo > 0.0 || h.slope.hi < 0.0;
        if a.side == b.side {
            let h = self.held(Cell {
                side: a.side,
                lo: a.lo.min(b.lo),
                hi: a.hi.max(b.hi),
            })?;
            if steady(&h) {
                return Some((h.w, h.grade));
            }
        }
        for (a, b) in [(a, b), (b, a)] {
            let (s, t) = (self.sides.get(a.side)?, self.sides.get(b.side)?);
            if s.next != Some(b.side) || (a.side == b.side && a == b) {
                continue;
            }
            // `a` on to its side's end, `b` back to its side's start
            let (mut a, mut b) = (a, b);
            if s.ahead {
                a.hi = s.hi;
            } else {
                a.lo = s.lo;
            }
            if t.ahead {
                b.lo = t.lo;
            } else {
                b.hi = t.hi;
            }
            let (h, k) = (self.held(a)?, self.held(b)?);
            let up = |h: &Held, ahead: bool| (h.slope.lo > 0.0) == ahead;
            if steady(&h) && steady(&k) && up(&h, s.ahead) == up(&k, t.ahead) {
                let ([hx, hy], [kx, ky]) = (h.w, k.w);
                return Some(([hx.hull(kx), hy.hull(ky)], h.grade.max(k.grade)));
            }
        }
        None
    }

    /// The directions of the tracks of the offsets `w` over `parts`, from the start tangent,
    /// of every velocity within `by` of the flat motion's.
    fn directions(&self, w: [Ivl; 2], parts: &[Part], by: impl Fn(&Part) -> f64) -> Option<Ivl> {
        let [wx, wy] = w;
        let mut near = self.lean;
        let mut all: Option<Ivl> = None;
        for p in parts {
            let by = by(p);
            let (ahead, aside) = (Ivl::from(1.0) - p.bend * wy, p.bend * wx);
            let a = lifted(angle(widened(ahead, by), widened(aside, by))?, near);
            near = a.mid();
            let a = a + p.turn;
            all = Some(all.map_or(a, |b| b.hull(a)));
        }
        all
    }

    /// Whether the offsets `w` cross every section over `parts` the way the path does.
    ///
    /// The flat velocity `v` crosses a section at `across |v| cos` of the angle to its normal's
    /// part in the plane; the true one's crossing is within `strays`, and the section's tilt
    /// times its size, of that.
    fn crosses_one_way(&self, w: [Ivl; 2], parts: &[Part]) -> bool {
        let turn = parts.iter().map(|p| p.turn).reduce(Ivl::hull);
        let by = |p: &Part| {
            let strays = p.strays(&self.leaves);
            let speed = 1.0 + p.bend.mag() * self.leaves.arm + strays;
            (strays + self.leaves.tilt * speed) / self.across * (1.0 + gamma(16))
        };
        let (Some(turn), Some(d)) = (turn, self.directions(w, parts, by)) else {
            return false;
        };
        let normal = sum(turn, self.lean);
        d.hi < normal.lo + FRAC_PI_2 - ANGLE_SLACK && d.lo > normal.hi - FRAC_PI_2 + ANGLE_SLACK
    }

    /// A box about the tracks of the offsets `w` over `parts`.
    fn track(w: [Ivl; 2], parts: &[Part]) -> Option<[Ivl; 2]> {
        let [wx, wy] = w;
        parts
            .iter()
            .map(|p| {
                let ([c, s], [x, y]) = (turned(p.turn), p.at);
                [x + wx * c - wy * s, y + wx * s + wy * c]
            })
            .reduce(|[a, b], [c, d]| [a.hull(c), b.hull(d)])
    }

    fn pair_clear(&self, (a, b): (Cell, Cell), (s, t): ([f64; 2], [f64; 2])) -> Option<bool> {
        let (h, k) = (self.held(a)?, self.held(b)?);
        let off = self.leaves;
        if h.y.hi + off.height < k.y.lo || k.y.hi + off.height < h.y.lo {
            return Some(true);
        }
        let ([s0, s1], [t0, t1]) = (s, t);
        let near = Self::track(h.w, &self.over(s0, s1)?)?;
        if apart(
            near,
            Self::track(k.w, &self.over(t0, t1)?)?,
            self.zone + off.side,
        ) {
            return Some(true);
        }
        if self.stretch_clear((a, b), (h.w, k.w), &self.over(s0.min(t0), s1.max(t1))?) {
            return Some(true);
        }
        // two parts of a ring are joined the other way round too
        Some(match self.other_way(s, t) {
            Some((from, to)) => self.stretch_clear((a, b), (h.w, k.w), &self.over_join(from, to)?),
            None => false,
        })
    }

    /// The stretch of a ring that holds the parts `s` and `t` of it over its join, as
    /// [`Self::over_join`] takes it; `None` for parts that overlap, and on an open path.
    fn other_way(&self, [s0, s1]: [f64; 2], [t0, t1]: [f64; 2]) -> Option<(f64, f64)> {
        if !self.ring {
            None
        } else if s1 <= t0 {
            Some((t0, s1))
        } else if t1 <= s0 {
            Some((s0, t1))
        } else {
            None
        }
    }

    /// Whether the outline parts `a` and `b`, of the offsets `h` and `k`, meet nowhere because of
    /// how they run over `both`, a stretch of the path that holds the two.
    fn stretch_clear(
        &self,
        (a, b): (Cell, Cell),
        (h, k): ([Ivl; 2], [Ivl; 2]),
        both: &[Part],
    ) -> bool {
        let off = self.leaves;
        if self.crosses_one_way(h, both) || self.crosses_one_way(k, both) {
            return true;
        }
        self.one_way_up(a, b).is_some_and(|(w, grade)| {
            // points `d` apart on the outline that come to one height climbed `d / grade`
            // less the tilt of `d` between their sections, by the stray velocity alone
            let kept = 1.0 - off.tilt * grade;
            let by = |p: &Part| p.strays(&off) * (1.0 + grade / kept) * (1.0 + gamma(16));
            kept > 0.0
                && self
                    .directions(w, both, by)
                    .is_some_and(|d| d.hi - d.lo < PI - ANGLE_SLACK)
        })
    }

    /// Whether the outline part `c` over the stretch `s` keeps clear of the section at the
    /// path's start, or of the one at its `end`; `along` is [`Self::along`].
    fn cap_clear(&self, c: Cell, s: [f64; 2], end: bool, along: Ivl) -> Option<bool> {
        let w = self.held(c)?.w;
        let [s0, s1] = s;
        let last = self.segs.len() as f64;
        let cap = self.over(if end { last } else { 0.0 }, if end { last } else { 0.0 })?;
        let [a, b] = if end { [s0, last] } else { [0.0, s1] };
        if self.crosses_one_way(w, &self.over(a, b)?) {
            return Some(true);
        }
        let walls = Self::track(w, &self.over(s0, s1)?)?;
        Some(self.off_section(walls, Self::track(w, &cap)?, &cap, along))
    }

    /// Whether everything in `walls` keeps more than the zone off the section `cap` holds: off
    /// its plane, on either side (a ring's end comes back behind its start), or past the
    /// profile's ends along it. `own` is the same offsets at that section: its points at one
    /// height lie on a line square to its normal's part in the path's plane, and lie `along` it
    /// from the path.
    fn off_section(&self, walls: [Ivl; 2], own: [Ivl; 2], cap: &[Part], along: Ivl) -> bool {
        let Some((turn, at)) = cap.first().map(|p| (sum(p.turn, self.lean), p.at)) else {
            return false;
        };
        let ([c, s], [x, y], [ox, oy], [px, py]) = (turned(turn), walls, own, at);
        let off = |v: Ivl, from: Ivl, by: f64| v.lo > from.hi + by || v.hi < from.lo - by;
        // off the true section's plane by `across` of what it is off the flat one's, less what
        // the leftover motion and the section's tilt take from it
        let (leaves, dx, dy) = (self.leaves, x - ox, y - oy);
        let far = dx.mag() + dy.mag() + leaves.height;
        let lost = (leaves.height + leaves.side + leaves.tilt * far) / self.across;
        off(dx * c + dy * s, Ivl::from(0.0), self.zone + lost)
            || off((y - py) * c - (x - px) * s, along, self.zone + leaves.side)
    }

    /// How far the profile's points lie along a section's line from the path
    /// ([`Self::off_section`]), read over its outline's steps.
    fn along(&self, work: &mut Work<'_>) -> Result<Ivl, Halt> {
        let [c, s] = turned(Ivl::from(self.lean));
        let mut all: Option<Ivl> = None;
        for side in 0..self.sides.len() {
            for k in 0..OUTLINE_STEPS {
                work.charge(1)?;
                let held = self.step(side, k).and_then(|c| self.held(c));
                let [x, y] = held.ok_or(Halt::Unread)?.w;
                let here = y * c - x * s;
                all = Some(all.map_or(here, |a| a.hull(here)));
            }
        }
        all.ok_or(Halt::Unread)
    }

    /// [`Self::along`], and how far the points lie off that line through the path, along the
    /// section's normal's part in the plane: nothing but rounding for a profile that leans only
    /// about the plane's normal.
    fn across_and_off(&self, work: &mut Work<'_>) -> Result<[Ivl; 2], Halt> {
        let [c, s] = turned(Ivl::from(self.lean));
        let mut off: Option<Ivl> = None;
        for side in 0..self.sides.len() {
            for k in 0..OUTLINE_STEPS {
                work.charge(1)?;
                let held = self.step(side, k).and_then(|c| self.held(c));
                let [x, y] = held.ok_or(Halt::Unread)?.w;
                let here = x * c + y * s;
                off = Some(off.map_or(here, |a| a.hull(here)));
            }
        }
        Ok([self.along(work)?, off.ok_or(Halt::Unread)?])
    }

    /// Whether two points `p` and `q` of the profile, one of each of the `offsets`, that lie on
    /// sections of `both` at places `s` and `t` whose tangents have turned by `turns`, are two
    /// places.
    ///
    /// Suppose they were one: `p` at `s` is `q` at `t`. Carry `p` on from `s` to `t`, or `q` from
    /// `t` back to `s`. In the frame's own terms both tracks are the one vector `D`, from `q` to
    /// `p` in the section at `t`, and in the section at `s`: whichever way the profile leans out
    /// of the path's plane, `D` lies in the profile's own plane, tilted as the section is.
    ///
    /// **On a path in its plane** every point keeps its height, so `D` has none, and lies on the
    /// line the section cuts the path's plane in: along `x`, square to the part `m` of the
    /// section's normal in the plane. Let the directions of both tracks' velocities lie in an open
    /// range less than a half turn wide. Every direction `e` within a quarter turn of all of that
    /// range is one `D` gains along. If such an `e` lies to the left of one section's `m`, `D`
    /// does not point right along that section's `x`; if one lies to the right of a section's
    /// `m`, it does not point left along that one's. So `D` is nothing, and the tracks have
    /// no length: the two places on the path are one too.
    ///
    /// **Off its plane** the carried velocity strays from the flat one by [`Part::strays`], `z`
    /// per unit of path: that much in the plane, and that much out of it, so that `D` climbs by
    /// at most the sum of `z`. In a section whose normal has the part `across` in the plane, a
    /// climb of `h` moves `D` off the line of `x` by at most `h / across`. That part grows with
    /// the track as the velocity's own does, so it is taken as one more stray velocity of
    /// `z / across`. The section itself is tilted by `tilt` or less, which turns `D` off the line by
    /// `tilt / across` of its length and of its climb: the slack on each angle is four times the
    /// first, and a second `z / across` is over the last while `4 tilt` is under `across`.
    ///
    /// The slack comes off both ends of the range of `e`, which must keep some width.
    fn runs_on(&self, offsets: [[Ivl; 2]; 2], turns: [Ivl; 2], both: &[Part]) -> bool {
        let lean = 4.0 * self.leaves.tilt / self.across;
        if lean >= 1.0 || lean.is_nan() {
            return false;
        }
        let by = |p: &Part| p.strays(&self.leaves) * (1.0 + 2.0 / self.across) * (1.0 + gamma(16));
        let [Some(a), Some(b)] = offsets.map(|w| self.directions(w, both, by)) else {
            return false;
        };
        let d = a.hull(b);
        let slack = lean + ANGLE_SLACK;
        let (least, most) = (d.hi - FRAC_PI_2 + slack, d.lo + FRAC_PI_2 - slack);
        if least >= most {
            return false;
        }
        let normals = turns.map(|t| sum(t, self.lean));
        normals
            .iter()
            .any(|n| n.hi + slack < most && least < n.lo + PI - slack)
            && normals
                .iter()
                .any(|n| n.lo - slack > least && most > n.hi - PI + slack)
    }

    /// Halves the path's parts until each carries all the `offsets` over its sections the way the
    /// path runs: near a bend hardly wider than they reach its curvature is read closer. The place
    /// of a least part that does not, if there is one.
    fn read_until_forward(
        &mut self,
        offsets: [Ivl; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<f64>, Halt> {
        let mut read = Vec::with_capacity(self.parts.len());
        for &part in &self.parts {
            let mut todo = vec![(part, 0)];
            while let Some((p, depth)) = todo.pop() {
                work.charge(self.unit())?;
                if self.crosses_one_way(offsets, &[p]) {
                    read.push(p);
                    continue;
                }
                if depth == MOST_HALVINGS {
                    return Ok(Some(p.lo));
                }
                let [first, last] = halved([p.lo, p.hi]);
                for [lo, hi] in [last, first] {
                    let half = self.part(lo, hi, p.turn.mid()).ok_or(Halt::Unread)?;
                    todo.push((half, depth + 1));
                }
            }
        }
        self.parts = read;
        Ok(None)
    }

    /// Whether the whole strip the sections sweep in the path's plane covers no place twice, as
    /// [`Self::clear`]: every offset the profile has at any height, held at every height
    /// ([`Self::runs_on`]). What it clears is clear for any outline of that width, at a hundredth
    /// of the outline's own pairs.
    fn strip_clear(&mut self, work: &mut Work<'_>) -> Result<Option<[f64; 2]>, Halt> {
        let [along, off] = self.across_and_off(work)?;
        let [c, s] = turned(Ivl::from(self.lean));
        let offsets = |[lo, hi]: [f64; 2]| {
            let r = Ivl::checked(lo, hi);
            [off * c - r * s, off * s + r * c]
        };
        let size = |r: [f64; 2]| r[1] - r[0];
        let arm = along.mag() + off.mag();
        let (all, whole) = ([along.lo, along.hi], [0.0, self.segs.len() as f64]);
        if let Some(at) = self.read_until_forward(offsets(all), work)? {
            return Ok(Some([at, at]));
        }
        let mut todo = vec![((all, whole), (all, whole), 0)];
        while let Some(((a, s), (b, t), depth)) = todo.pop() {
            work.pair(self.unit())?;
            let (h, k) = (offsets(a), offsets(b));
            let (over_s, over_t) = (self.over(s[0], s[1]), self.over(t[0], t[1]));
            let (over_s, over_t) = (over_s.ok_or(Halt::Unread)?, over_t.ok_or(Halt::Unread)?);
            let tracks = (Self::track(h, &over_s), Self::track(k, &over_t));
            let (near, far) = (tracks.0.ok_or(Halt::Unread)?, tracks.1.ok_or(Halt::Unread)?);
            if apart(near, far, self.zone + self.leaves.side) {
                continue;
            }
            let turned = |over: &[Part]| over.iter().map(|p| p.turn).reduce(Ivl::hull);
            let (first, last) = (turned(&over_s), turned(&over_t));
            let turns = [first.ok_or(Halt::Unread)?, last.ok_or(Halt::Unread)?];
            let held = self.over(s[0].min(t[0]), s[1].max(t[1]));
            if self.runs_on([h, k], turns, &held.ok_or(Halt::Unread)?) {
                continue;
            }
            if let Some((from, to)) = self.other_way(s, t) {
                let on = self.whole_turns().ok_or(Halt::Unread)?;
                let [u, v] = turns;
                let turns = if s[0] < t[0] {
                    [sum(u, on), v]
                } else {
                    [u, sum(v, on)]
                };
                let held = self.over_join(from, to).ok_or(Halt::Unread)?;
                if self.runs_on([h, k], turns, &held) {
                    continue;
                }
            }
            if depth == MOST_HALVINGS {
                return Ok(Some([s[0].min(t[0]), s[0].max(t[0])]));
            }
            let moved = [over_s, over_t]
                .iter()
                .filter_map(|over| {
                    let each = over.iter().map(|p| (p.at, p.turn));
                    each.reduce(|([x, y], t), ([u, v], r)| ([x.hull(u), y.hull(v)], t.hull(r)))
                })
                .map(|([x, y], t)| (x.hi - x.lo).max(y.hi - y.lo) + arm * (t.hi - t.lo))
                .fold(0.0, f64::max);
            // a part against itself: the two mixed halves are one pair
            let own = a == b && s == t;
            let split = |(r, s): ([f64; 2], [f64; 2])| {
                if size(a).max(size(b)) > moved {
                    halved(r).map(|r| (r, s))
                } else {
                    halved(s).map(|s| (r, s))
                }
            };
            for (i, p) in split((a, s)).into_iter().enumerate() {
                for (j, q) in split((b, t)).into_iter().enumerate() {
                    if !(own && i > j) {
                        todo.push((p, q, depth + 1));
                    }
                }
            }
        }
        Ok(None)
    }

    /// Whether one of `cells` is still wider than [`FINE_OUTLINE`] of the `outline`, or than
    /// the farthest a point of it moves over one of `stretches`: halving the stretches alone
    /// would leave the boxes as wide as the cell.
    fn outline_first(
        &self,
        cells: &[Cell],
        stretches: &[[f64; 2]],
        outline: &[Ivl; 2],
    ) -> Option<bool> {
        let extent = |w: &[Ivl; 2]| w.iter().map(|i| i.hi - i.lo).fold(0.0, f64::max);
        let far = |i: &Ivl| i.lo.abs().max(i.hi.abs());
        let (mut widest, mut arm) = (0.0_f64, 0.0_f64);
        for &c in cells {
            let w = self.held(c)?.w;
            widest = widest.max(extent(&w));
            arm = arm.max(w.iter().map(far).sum());
        }
        if widest > FINE_OUTLINE * extent(outline) {
            return Some(true);
        }
        let mut moved = 0.0_f64;
        for &[a, b] in stretches {
            let hull = self
                .over(a, b)?
                .into_iter()
                .map(|p| (p.at, p.turn))
                .reduce(|([x, y], t), ([u, v], r)| ([x.hull(u), y.hull(v)], t.hull(r)))?;
            moved = moved.max(extent(&hull.0) + arm * (hull.1.hi - hull.1.lo));
        }
        Some(widest > moved)
    }

    /// Whether the walls are proved clear of each other and of the ends' sections, and those
    /// of each other: `None`, or the two places on the path of a least part that is not.
    fn clear(&self, work: &mut Work<'_>) -> Result<Option<[f64; 2]>, Halt> {
        let whole = [0.0, self.segs.len() as f64];
        let cells: Vec<Cell> = (0..self.sides.len())
            .filter_map(|i| self.whole(i))
            .collect();
        let mut outline: Option<[Ivl; 2]> = None;
        for &c in &cells {
            work.charge(1)?;
            let [x, y] = self.held(c).ok_or(Halt::Unread)?.w;
            outline = Some(outline.map_or([x, y], |[a, b]| [a.hull(x), b.hull(y)]));
        }
        let outline = outline.ok_or(Halt::Unread)?;
        let along = self.along(work)?;
        // the end sections keep clear of the walls: a ring has none
        let caps: &[bool] = if self.ring { &[] } else { &[false, true] };
        for &end in caps {
            for &c in &cells {
                let near = self.cell_clear_of(c, whole, end, (along, &outline), work)?;
                if near.is_some() {
                    return Ok(near);
                }
            }
        }
        // and of each other: every point of one off the other
        let ends = whole.map(|x| self.over(x, x));
        let [Some(start), Some(stop)] = ends else {
            return Err(Halt::Unread);
        };
        for &c in cells.iter().filter(|_| !self.ring) {
            let mut todo = vec![(c, 0)];
            while let Some((c, depth)) = todo.pop() {
                work.pair(self.unit())?;
                let w = self.held(c).ok_or(Halt::Unread)?.w;
                let (first, last) = (Self::track(w, &start), Self::track(w, &stop));
                let (first, last) = (first.ok_or(Halt::Unread)?, last.ok_or(Halt::Unread)?);
                if self.off_section(last, first, &start, along) {
                    continue;
                }
                if depth == MOST_HALVINGS {
                    return Ok(Some(whole));
                }
                todo.extend(halves(c).map(|c| (c, depth + 1)));
            }
        }
        // every two parts of the walls, one pair of sides after the other: only what is left of
        // one is held
        for (i, &a) in cells.iter().enumerate() {
            for &b in cells.iter().skip(i) {
                let near = self.two_clear((a, b), whole, &outline, work)?;
                if near.is_some() {
                    return Ok(near);
                }
            }
        }
        Ok(None)
    }

    /// [`Self::cap_clear`] of all of the side `c` over the path `whole`, by halves; as
    /// [`Self::clear`].
    fn cell_clear_of(
        &self,
        c: Cell,
        whole: [f64; 2],
        end: bool,
        (along, outline): (Ivl, &[Ivl; 2]),
        work: &mut Work<'_>,
    ) -> Result<Option<[f64; 2]>, Halt> {
        let mut todo = vec![(c, whole, 0)];
        while let Some((c, s, depth)) = todo.pop() {
            work.pair(self.unit())?;
            if self.cap_clear(c, s, end, along).ok_or(Halt::Unread)? {
                continue;
            }
            if depth == MOST_HALVINGS {
                let [lo, hi] = whole;
                let [from, _] = s;
                return Ok(Some(if end { [from, hi] } else { [lo, from] }));
            }
            let first = self.outline_first(&[c], &[s], outline);
            if first.ok_or(Halt::Unread)? {
                todo.extend(halves(c).map(|c| (c, s, depth + 1)));
            } else {
                todo.extend(halved(s).map(|s| (c, s, depth + 1)));
            }
        }
        Ok(None)
    }

    /// [`Self::pair_clear`] of all of the sides `pair` over the path `whole`, by halves; as
    /// [`Self::clear`].
    fn two_clear(
        &self,
        pair: (Cell, Cell),
        whole: [f64; 2],
        outline: &[Ivl; 2],
        work: &mut Work<'_>,
    ) -> Result<Option<[f64; 2]>, Halt> {
        let mut todo = vec![(pair, (whole, whole), 0)];
        while let Some(((a, b), (s, t), depth)) = todo.pop() {
            work.pair(self.unit())?;
            if self.pair_clear((a, b), (s, t)).ok_or(Halt::Unread)? {
                continue;
            }
            if depth == MOST_HALVINGS {
                let ([from, _], [to, _]) = (s, t);
                return Ok(Some([from.min(to), from.max(to)]));
            }
            let outline_first = self
                .outline_first(&[a, b], &[s, t], outline)
                .ok_or(Halt::Unread)?;
            // a part against itself: the two mixed halves are one pair
            let own = a == b && s == t;
            for i in 0..2 {
                for j in 0..2 {
                    if own && i > j {
                        continue;
                    }
                    let next = if outline_first {
                        let (Some(&p), Some(&q)) = (halves(a).get(i), halves(b).get(j)) else {
                            continue;
                        };
                        ((p, q), (s, t))
                    } else {
                        let (Some(&p), Some(&q)) = (halved(s).get(i), halved(t).get(j)) else {
                            continue;
                        };
                        ((a, b), (p, q))
                    };
                    todo.push((next.0, next.1, depth + 1));
                }
            }
        }
        Ok(None)
    }

    /// Whether two walls are shown to meet: some stretch of the outline, higher (or lower)
    /// within than at both its ends, crosses the section at the path's start forwards and the
    /// one at `at` backwards, all of it (module docs).
    fn meets(&self, at: f64, work: &mut Work<'_>) -> Result<bool, Halt> {
        let (Some(start), Some(tight)) = (self.over(0.0, 0.0), self.over(at, at)) else {
            return Ok(false);
        };
        if self.leaves.height + self.leaves.side > self.zone {
            return Ok(false);
        }
        // stretches of six steps, one from every step: an extreme lies well inside one
        let steps = f64::from(OUTLINE_STEPS);
        for side in 0..self.sides.len() {
            for k in 0..OUTLINE_STEPS {
                let over = [f64::from(k) / steps, f64::from(k + 6) / steps];
                if self.peaks(side, over, work)?
                    && self.turns_back(side, over, (&start, &tight), work)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// Whether the outline's height is more half way over the stretch from `a` to `b` than at
    /// both its ends, or less.
    fn peaks(&self, side: usize, [a, b]: [f64; 2], work: &mut Work<'_>) -> Result<bool, Halt> {
        work.charge(1)?;
        let height = |x: f64| self.held(self.place(side, x)?).map(|h| h.y);
        let (Some(from), Some(mid), Some(to)) = (height(a), height(0.5 * (a + b)), height(b))
        else {
            return Ok(false);
        };
        Ok(mid.lo > from.hi.max(to.hi) || mid.hi < from.lo.min(to.lo))
    }

    /// Whether some stretch round the extreme within `over` crosses the section at `start`
    /// forwards and the one at `tight` backwards, all of it.
    fn turns_back(
        &self,
        side: usize,
        mut over: [f64; 2],
        (start, tight): (&[Part], &[Part]),
        work: &mut Work<'_>,
    ) -> Result<bool, Halt> {
        // how fast the offsets `w` cross the section: the sign is the path's own at the start
        let (cos, sin) = (fmath::cos(self.lean), fmath::sin(self.lean));
        let rounded = Ivl::new(-ANGLE_SLACK, ANGLE_SLACK);
        let speed = |[wx, wy]: [Ivl; 2], p: &Part| {
            (Ivl::from(1.0) - p.bend * wy) * (Ivl::from(cos) + rounded)
                + p.bend * wx * (Ivl::from(sin) + rounded)
        };
        for _ in 0..MOST_HALVINGS {
            work.charge(1)?;
            let Some(w) = self.stretch(side, over) else {
                return Ok(false);
            };
            if start.iter().all(|p| speed(w, p).lo > 0.0)
                && tight.iter().all(|p| speed(w, p).hi < 0.0)
            {
                return Ok(true);
            }
            if tight.iter().any(|p| speed(w, p).lo > 0.0) {
                return Ok(false);
            }
            // the half of it round the same extreme: five of them, so that one has it well
            // inside its middle
            let [a, b] = over;
            let (eighth, half) = (0.125 * (b - a), 0.5 * (b - a));
            let mut next = None;
            for j in 0..=4_u32 {
                let from = a + f64::from(j) * eighth;
                if self.peaks(side, [from, from + half], work)? {
                    next = Some([from, from + half]);
                    break;
                }
            }
            let Some(next) = next else {
                return Ok(false);
            };
            over = next;
        }
        Ok(false)
    }

    /// The point of the outline at `x` along `side`, as its loop runs, as a part of the whole
    /// side; past 1 on the side that follows.
    fn place(&self, side: usize, x: f64) -> Option<Cell> {
        let s = self.sides.get(side)?;
        if x > 1.0 {
            return self.place(s.next?, x - 1.0);
        }
        let x = if s.ahead { x } else { 1.0 - x };
        let at = (s.lo + (s.hi - s.lo) * x).clamp(s.lo, s.hi);
        Some(Cell {
            side,
            lo: at,
            hi: at,
        })
    }

    /// The offsets of the outline from `a` to `b` along `side`, as [`Self::place`] reads them.
    fn stretch(&self, side: usize, [a, b]: [f64; 2]) -> Option<[Ivl; 2]> {
        let within = |a: f64, b: f64, side: usize| {
            let (p, q) = (self.place(side, a)?, self.place(side, b)?);
            let (lo, hi) = (p.lo.min(q.lo), p.hi.max(q.hi));
            self.held(Cell { side, lo, hi }).map(|h| h.w)
        };
        if b <= 1.0 {
            return within(a, b, side);
        }
        let next = self.sides.get(side)?.next?;
        if a >= 1.0 {
            return self.stretch(next, [a - 1.0, b - 1.0]);
        }
        let ([x, y], [u, v]) = (within(a, 1.0, side)?, within(0.0, b - 1.0, next)?);
        Some([x.hull(u), y.hull(v)])
    }

    /// The `k`-th of the [`OUTLINE_STEPS`] equal steps along `side`, as its loop runs.
    fn step(&self, side: usize, k: u32) -> Option<Cell> {
        let s = self.sides.get(side)?;
        let k = if s.ahead {
            k
        } else {
            (OUTLINE_STEPS - 1).checked_sub(k)?
        };
        let at = |k: u32| s.lo + (s.hi - s.lo) * (f64::from(k) / f64::from(OUTLINE_STEPS));
        Some(Cell {
            side,
            lo: at(k),
            hi: at(k + 1),
        })
    }
}

fn halved([a, b]: [f64; 2]) -> [[f64; 2]; 2] {
    let mid = 0.5 * (a + b);
    [[a, mid], [mid, b]]
}

fn halves(c: Cell) -> [Cell; 2] {
    halved([c.lo, c.hi]).map(|[lo, hi]| Cell { lo, hi, ..c })
}

/// Whether the walls the outline `loops` on `plane` sweeps along `segs`, a run without corners in
/// the plane of unit normal `normal`, keep clear of each other (module docs): `closed` loops, or
/// the runs of an open chain, whose ends do not join. `tight` is the place, a piece and its
/// parameter, where the sections turn back; `None` where they turn back nowhere, or are not known
/// to. `ring` for a path that closes smoothly on its start.
///
/// # Errors
///
/// [`PropertyError::Exhausted`] or [`PropertyError::Stopped`]: `budget` ran out or `stop` was
/// set.
#[allow(clippy::too_many_arguments)]
pub(crate) fn clear(
    segs: &[PathSeg],
    (loops, closed, plane): (&[&[Segment]], bool, &Frame),
    normal: Vec3,
    start: (Point3, Vec3),
    tight: Option<(usize, f64)>,
    (zone, ring): (f64, bool),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Standing, PropertyError> {
    let mut work = Work {
        budget,
        stop,
        seen: 0,
    };
    let mut read = || {
        let mut walls = Walls::new(
            segs,
            (loops, closed),
            plane,
            normal,
            start,
            (zone, ring),
            &mut work,
        )?;
        if let Some((piece, x)) = tight
            && walls.meets(piece as f64 + x, &mut work)?
        {
            return Ok(Standing::Crosses);
        }
        // where no section is known to turn back, the strip they sweep is asked first
        let mut strip = None;
        if tight.is_none() {
            strip = match walls.strip_clear(&mut work) {
                Ok(None) => return Ok(Standing::Clear),
                Ok(near) => near,
                Err(Halt::Unread) => None,
                Err(ended) => return Err(ended),
            };
        }
        // perf: what the strip does not clear, the walls' heights may
        work.seen = 0;
        let last = segs.len().saturating_sub(1);
        let place = |at: f64| {
            let piece = (at as usize).min(last);
            (piece, at - piece as f64)
        };
        let near = match walls.clear(&mut work) {
            Ok(None) => return Ok(Standing::Clear),
            Ok(near) => near,
            Err(Halt::Unread) => strip,
            Err(ended) => return Err(ended),
        };
        Ok(Standing::Undecided(near.map(|near| near.map(place))))
    };
    match read() {
        Ok(found) => Ok(found),
        Err(Halt::Unread) => Ok(Standing::Undecided(None)),
        Err(Halt::Ended(why)) => Err(why),
    }
}

#[cfg(test)]
mod tests;
