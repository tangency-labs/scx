// Written for solidcorex. Apache-2.0.
//! How much of a sweep's volume the cuts on the planes halving its corners leave out or add,
//! held between a least and a greatest value (PF10913).
//!
//! Beside an arc the two runs of a corner meet on a curve (module `locus`), and the plane
//! halving the corner is not that curve. What the cut on it does is read in one of two ways,
//! picked by the profile:
//!
//! - **By levels**, any profile. A profile point `d` inside the path runs on the path's curve
//!   moved `d`; the plane and the locus each take some length of it. Over a slab of levels the
//!   loss is the profile's area there ([`Outline::between`], a boundary integral, exact for
//!   lines and circles wherever the slab lies, so no vertex, hole or arc's extremum has to be
//!   found) times that difference in length. Along the plane and along the locus the feet only
//!   go away from the corner as the level grows (`ds = cot(a) dd / (1 - k d)`, `k` the side's
//!   bend, `a` the angle between the side and the plane or the locus, under a right angle), so
//!   their places at the two ends of a slab hold those between, and with them the angles and
//!   the slope of the difference. What a cutter takes of an arc that comes back past the plane
//!   is held the same way. Nothing is taken off for what the other run may hold of it.
//! - **In the plane**, a profile that fills the box round it but for [`FILLS`] of it and holds the
//!   path or lies outside the corner. There a point of the corner's plane is in a run's
//!   sweep or not, at every height alike; what the profile leaves out of its box, all along the
//!   runs, is counted as lost. Each side's band is divided in cells, and a cell is
//!   settled where the distances from its middle, a cell's radius to either side, put the whole
//!   of it in what is left of the other side's run or of the next one's past that
//!   ([`InPlane::held`]), or of any run of the path, if it has no more than [`PIECES`] pieces
//!   ([`InPlane::elsewhere_held`]), or cut and nearer to the other side than to its own (no run
//!   keeps that), or neither cut nor nearer to the other side while outside its band. A cell not
//!   settled counts as lost, all of it. Of a side that is one line, what is swept on past its
//!   far corner is divided so as well ([`Tip`]), but where the corner is between two lines: the
//!   plane here may cut that short too.
//!
//! - **In the plane by rows**, where the corners are not told right so: a profile each of whose
//!   rows (the points at one height) is one stretch that holds the path, which is shown of its
//!   outline ([`Outline::rows`]). A row that holds the level `d` holds all from 0 to `d`, so a
//!   point cut at `d` and held by the other run at `d2` is lost in no more rows than end between
//!   the two; how many reach a level is held by the profile's areas to either side of it
//!   ([`Outline::reaching`]). The rest is the reading in the plane, with what a run holds kept to
//!   those levels ([`InPlane::read_rows`]).
//!
//! The part with the most in doubt is halved until the greatest loss is allowed, the least is
//! not, or [`STEPS`] are used up, which is a refusal too.
//!
//! Rounding: each end of a [`Between`] is rounded outward at every step. A foot is a number
//! only to start from; it is held by two places to either side of it where the sign of what is
//! zero there is certain ([`Step::bracket`]). [`ROUND`] of the sizes that go in covers what is
//! worked out in plain floating point (places, areas, distances), a few operations each.
//!
//! Not asked: where the pieces of two sides meet away from their corner (module
//! `walls::crossing`), and of a side that leaves the corner's plane the pieces from there on.

use core::cmp::Ordering;
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use std::collections::BinaryHeap;
use std::rc::Rc;

use scx_num::budget::{Stop, Stopped};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Vec2;
use scx_num::wrap_angle;
use scx_planar::{Region, Segment};

use super::locus::{Corner, Cut, Locus, Round, Step};
use crate::error::MakeError;

/// How far, of the whole, the volume of a sweep may be off by its corners' flat cuts: what the
/// tests of a sweep hold it to.
const FLAT_CUTS: f64 = 1e-6;

/// The most parts halved for each corner of a path before the answer is left in doubt.
const STEPS: usize = 1 << 14;

/// What some dozens of floating point operations may be off by, of the greatest size in them.
const ROUND: f64 = 1e-14;

/// How much of the box round it a profile may leave out and still be read as the box; what it
/// leaves out is then counted as lost ([`InPlane::missed`]).
const FILLS: f64 = 1e-9;

/// The pieces of a profile read between two looks at whether to stop.
pub(super) const POLL: usize = 1024;

/// What the volume estimated from below, and sums of many parts, may be off by, of the whole.
const SUMS: f64 = 1e-10;

/// The slabs what a corner takes of the volume is held with.
const COARSE: u32 = 32;

/// The most pieces of a path all of whose runs are asked what they hold.
pub(super) const PIECES: usize = 64;

/// What the flat cuts of a path's corners do.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Told {
    /// They are right, within [`FLAT_CUTS`] of the volume.
    Right,
    /// They are off by more, or not shown to be off by less; the most at this corner.
    Lost(usize),
    /// Not judged at these corners, and right at every other: an arc next to each leaves the
    /// corner's plane. The plane halving it is what solidcore and the tests cut it on, and that
    /// loses a little (PF11451).
    Unread(Vec<usize>),
}

/// The least and the greatest a value may be, rounded outward.
#[derive(Clone, Copy, Debug)]
struct Between {
    least: f64,
    most: f64,
}

impl Between {
    const ZERO: Self = Self {
        least: 0.0,
        most: 0.0,
    };

    /// The two in either order, as they are.
    fn of(a: f64, b: f64) -> Self {
        Self {
            least: a.min(b),
            most: a.max(b),
        }
    }

    fn about(at: f64, by: f64) -> Self {
        Self {
            least: (at - by).next_down(),
            most: (at + by).next_up(),
        }
    }

    fn hull(self, o: Self) -> Self {
        Self {
            least: self.least.min(o.least),
            most: self.most.max(o.most),
        }
    }

    fn plus(self, o: Self) -> Self {
        Self {
            least: (self.least + o.least).next_down(),
            most: (self.most + o.most).next_up(),
        }
    }

    fn less(self, o: Self) -> Self {
        self.plus(Self {
            least: -o.most,
            most: -o.least,
        })
    }

    fn times(self, o: Self) -> Self {
        // nothing times no bound is nothing
        let by = |a: f64, b: f64| if a == 0.0 || b == 0.0 { 0.0 } else { a * b };
        let all = [
            by(self.least, o.least),
            by(self.least, o.most),
            by(self.most, o.least),
            by(self.most, o.most),
        ];
        let (least, most) = all
            .into_iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, m), x| {
                (l.min(x), m.max(x))
            });
        Self {
            least: if least == 0.0 { 0.0 } else { least.next_down() },
            most: if most == 0.0 { 0.0 } else { most.next_up() },
        }
    }

    /// The part of both, which hold one value.
    fn narrowed(self, o: Self) -> Self {
        let both = Self {
            least: self.least.max(o.least),
            most: self.most.min(o.most),
        };
        if both.least <= both.most { both } else { self }
    }

    /// No more than `top`.
    fn capped(self, top: f64) -> Self {
        Self {
            least: self.least.min(top),
            most: self.most.min(top),
        }
    }

    fn at_least(self, bottom: f64) -> Self {
        Self {
            least: self.least.max(bottom),
            most: self.most.max(bottom),
        }
    }

    /// How far from zero.
    fn size(self) -> Self {
        Self {
            least: self.least.max(-self.most).max(0.0),
            most: self.most.max(-self.least),
        }
    }

    fn doubt(self) -> f64 {
        self.most - self.least
    }

    fn is_finite(self) -> bool {
        self.least.is_finite() && self.most.is_finite()
    }
}

/// A piece of a profile's outline in the corner's level (in from the path) and height.
#[derive(Clone, Copy, Debug)]
enum Edge {
    Line([Vec2; 2]),
    /// `mid + c cos t + s sin t` for `t` from 0 to `turned`.
    Round {
        mid: Vec2,
        c: Vec2,
        s: Vec2,
        turned: f64,
    },
}

/// A profile as the corner sees it.
#[derive(Clone, Debug)]
pub(super) struct Outline {
    /// Its loops, the outer one first; `None` for one of other curves than lines and circles.
    loops: Option<Vec<Vec<Edge>>>,
    /// The levels it lies between and how high it is.
    reach: [f64; 2],
    height: f64,
    /// No less than the area it leaves out of the box of the two.
    missing: f64,
    /// How many pieces it has.
    pieces: usize,
    /// What an area between two levels may be off by.
    slack: f64,
}

impl Outline {
    /// `region`, whose point `q` stands at the level `level.0 . q + level.1` and the height
    /// `up . q`; `reach` and `height` its box so seen.
    pub(super) fn new(
        region: &Region,
        level: (Vec2, f64),
        up: Vec2,
        reach: [f64; 2],
        height: f64,
        stop: &Stop,
    ) -> Result<Self, Stopped> {
        let seen = |v: Vec2| Vec2::new(level.0.dot(v), up.dot(v));
        let edge = |s: &Segment| {
            let from = seen(s.start().to_vec()) + Vec2::new(level.1, 0.0);
            match *s {
                Segment::Line { .. } => {
                    let to = seen(s.end().to_vec()) + Vec2::new(level.1, 0.0);
                    Some(Edge::Line([from, to]))
                }
                Segment::Arc { centre, sense, .. } | Segment::Circle { centre, sense, .. } => {
                    let a = s.start() - centre;
                    let way = if sense == Sense::Forward { 1.0 } else { -1.0 };
                    let turned = if matches!(s, Segment::Circle { .. }) {
                        TAU
                    } else {
                        let b = s.end() - centre;
                        let t = fmath::atan2(a.cross(b), a.dot(b)) * way;
                        if t < 0.0 { t + TAU } else { t }
                    };
                    Some(Edge::Round {
                        mid: from - seen(a),
                        c: seen(a),
                        s: seen(a.perp() * way),
                        turned,
                    })
                }
                _ => None,
            }
        };
        let [outer, inner] = reach;
        let wide = inner - outer;
        let mut loops = Some(Vec::new());
        // what areas may be off by: of any levels, and of the whole counted from its edge
        let (mut slack, mut off) = (0.0, 0.0);
        let (mut pieces, mut filled) = (0, 0.0);
        for (k, l) in core::iter::once(region.outer())
            .chain(region.holes())
            .enumerate()
        {
            pieces += l.segments().len();
            let mut edges = Vec::new();
            let mut area = 0.0;
            for part in l.segments().chunks(POLL) {
                stop.check()?;
                for e in part.iter().map(edge) {
                    let Some(e) = e else {
                        loops = None;
                        break;
                    };
                    let all = match e {
                        Edge::Line([a, b]) => a.length() + b.length(),
                        Edge::Round { mid, c, s, .. } => mid.length() + c.length() + s.length(),
                    };
                    let size = all + level.1.abs() + outer.abs() + inner.abs();
                    slack += ROUND * size * size;
                    off += ROUND
                        * size
                        * match e {
                            Edge::Line(_) => wide + height,
                            Edge::Round { .. } => size,
                        };
                    area += e.held(outer, inner);
                    edges.push(e);
                }
                if loops.is_none() {
                    break;
                }
            }
            filled += if k == 0 { area.abs() } else { -area.abs() };
            if let Some(loops) = &mut loops {
                loops.push(edges);
            }
        }
        // (also where the reading ended early)
        stop.check()?;
        let missing = if loops.is_some() {
            (wide * height - filled).max(0.0) + off
        } else {
            f64::INFINITY
        };
        Ok(Self {
            loops,
            reach,
            height,
            missing,
            pieces,
            slack,
        })
    }

    /// Whether it is read as the box round it.
    fn fills(&self) -> bool {
        let [outer, inner] = self.reach;
        self.missing <= FILLS * (inner - outer) * self.height
    }

    /// Whether each row of its outer loop, the points at one height, is one stretch that holds the
    /// level 0. `None` where that is not shown.
    ///
    /// Gone round with the inside on the left, the outline climbs where a row leaves the profile
    /// and falls where one enters it. So with every climbing part at levels of no less than 0 and
    /// every falling one at no more, a row that leaves at 0 or over cannot enter again after it.
    fn rows(&self, stop: &Stop) -> Result<Option<Rows>, Stopped> {
        let Some([edges, holes @ ..]) = self.loops.as_deref() else {
            return Ok(None);
        };
        let [outer, inner] = self.reach;
        let size = 1.0 + outer.abs() + inner.abs() + self.height;
        let near = 16.0 * ROUND * size;
        let mut area = 0.0;
        for part in edges.chunks(POLL) {
            stop.check()?;
            area += part.iter().map(|e| e.held(outer, inner)).sum::<f64>();
        }
        // (a row may end short of 0 by `near`: as much as rows of this height left out whole)
        let mut loose = near * self.height / (inner - outer);
        for part in edges.chunks(POLL) {
            stop.check()?;
            for (climb, [least, most]) in part.iter().flat_map(Edge::climbs) {
                let climb = climb * area.signum();
                if climb.abs() <= near {
                    // (as good as level: which way it goes is not known)
                    loose += near;
                } else if !(if climb > 0.0 {
                    least >= -near
                } else {
                    most <= near
                }) {
                    return Ok(None);
                }
            }
        }
        let mut gaps = Vec::with_capacity(holes.len());
        for hole in holes {
            let mut gap = [f64::INFINITY, f64::NEG_INFINITY];
            for part in hole.chunks(POLL) {
                stop.check()?;
                for (_, [least, most]) in part.iter().flat_map(Edge::climbs) {
                    gap = [gap[0].min(least - near), gap[1].max(most + near)];
                }
            }
            gaps.push(gap);
        }
        let whole = Self {
            loops: Some(vec![edges.clone()]),
            ..self.clone()
        };
        Ok(Some(Rows { loose, gaps, whole }))
    }

    /// The height of the rows that hold `level`, for a profile of [`Outline::rows`]: the farther
    /// from 0 the fewer, so no more than there are on the mean just before it, and no fewer than
    /// just past it.
    fn reaching(&self, level: f64, stop: &Stop) -> Result<Between, Stopped> {
        let [outer, inner] = self.reach;
        let by = 1e-5 * (inner - outer);
        let all = Between::about(self.height, 2.0 * ROUND * self.height);
        let mean = |from: f64, to: f64| -> Result<Between, Stopped> {
            let a = self.between([from, to], stop)?;
            Ok(Between {
                least: (a.least / (to - from)).next_down(),
                most: (a.most / (to - from)).next_up(),
            })
        };
        let (before, past) = if level > 0.0 {
            let before = (level > by).then(|| mean(level - by, level));
            (before, mean(level, level + by)?)
        } else if level < 0.0 {
            let before = (level < -by).then(|| mean(level, level + by));
            (before, mean(level - by, level)?)
        } else {
            return Ok(all);
        };
        let most = match before {
            Some(b) => b?.most.min(all.most),
            None => all.most,
        };
        Ok(Between {
            least: past.least.clamp(0.0, most),
            most,
        })
    }

    /// The area between the levels `from` and `to`: by Green's theorem the integral along the
    /// outline of the level, held to `from` and `to`, over the height.
    fn between(&self, [from, to]: [f64; 2], stop: &Stop) -> Result<Between, Stopped> {
        let all = Between::about((to - from) * self.height, ROUND * (to - from) * self.height);
        let Some(loops) = &self.loops else {
            return Ok(all.hull(Between::ZERO));
        };
        let mut area = 0.0;
        for (k, l) in loops.iter().enumerate() {
            let mut one = 0.0;
            for part in l.chunks(POLL) {
                stop.check()?;
                one += part.iter().map(|e| e.held(from, to)).sum::<f64>();
            }
            area += if k == 0 { one.abs() } else { -one.abs() };
        }
        Ok(Between::about(area, self.slack)
            .at_least(0.0)
            .capped(all.most))
    }
}

/// A profile each of whose rows, but for its holes, is one stretch that holds the path.
struct Rows {
    /// The height of the rows not known to be.
    loose: f64,
    /// The levels each hole lies between: there a row that goes on may hold nothing.
    gaps: Vec<[f64; 2]>,
    /// The profile without its holes.
    whole: Outline,
}

/// What a run is known to hold of a row: these levels, but for the gaps.
#[derive(Clone, Copy)]
struct Kept<'a> {
    levels: [f64; 2],
    gaps: &'a [[f64; 2]],
}

impl Kept<'_> {
    /// Whether a level no more than `e` from `level` may be in a gap.
    fn broken(&self, level: f64, e: f64) -> bool {
        self.gaps
            .iter()
            .any(|[from, to]| level + e >= *from && level - e <= *to)
    }
}

impl Edge {
    /// Its parts that only climb or only fall: by how much, and the levels each lies between.
    fn climbs(&self) -> Vec<(f64, [f64; 2])> {
        match *self {
            Self::Line([a, b]) => vec![(b.y - a.y, [a.x.min(b.x), a.x.max(b.x)])],
            Self::Round { mid, c, s, turned } => {
                let at = |t: f64| {
                    let (sin, cos) = fmath::sin_cos(t);
                    mid + c * cos + s * sin
                };
                // where it stands still in height, and in level
                let still = [fmath::atan2(s.y, c.y), fmath::atan2(s.x, c.x)];
                let mut stops = vec![0.0, turned];
                for t in still {
                    stops.extend([-2.0, -1.0, 0.0, 1.0, 2.0].map(|k| t + k * PI));
                }
                stops.retain(|t| *t >= 0.0 && *t <= turned);
                stops.sort_by(f64::total_cmp);
                stops
                    .iter()
                    .zip(stops.iter().skip(1))
                    .map(|(&p, &q)| {
                        let (a, b) = (at(p), at(q));
                        (b.y - a.y, [a.x.min(b.x), a.x.max(b.x)])
                    })
                    .collect()
            }
        }
    }

    /// The integral along it, over the height, of the level held to `from` and `to` and counted
    /// from `from`.
    fn held(&self, from: f64, to: f64) -> f64 {
        match *self {
            Self::Line([a, b]) => {
                let (rise, up) = (b.x - a.x, b.y - a.y);
                let at = |level: f64| {
                    let t = (level - a.x) / rise;
                    if t.is_finite() {
                        t.clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                };
                let mut stops = [0.0, at(from), at(to), 1.0];
                stops.sort_by(f64::total_cmp);
                stops
                    .iter()
                    .zip(stops.iter().skip(1))
                    .map(|(s, t)| {
                        let mid = a.x + rise * 0.5 * (s + t);
                        (mid.clamp(from, to) - from) * up * (t - s)
                    })
                    .sum()
            }
            Self::Round { mid, c, s, turned } => {
                let at = |t: f64| {
                    let (sin, cos) = fmath::sin_cos(t);
                    mid + c * cos + s * sin
                };
                let (span, top) = (fmath::hypot(c.x, s.x), fmath::atan2(s.x, c.x));
                let mut stops = vec![0.0, turned];
                for level in [from, to] {
                    // (not a number where the circle does not come to that level)
                    let half = fmath::acos((level - mid.x) / span);
                    for k in [-1.0, 0.0, 1.0] {
                        stops.extend([top - half + k * TAU, top + half + k * TAU]);
                    }
                }
                stops.retain(|t| *t >= 0.0 && *t <= turned);
                stops.sort_by(f64::total_cmp);
                stops
                    .iter()
                    .zip(stops.iter().skip(1))
                    .map(|(&p, &q)| {
                        let up = at(q).y - at(p).y;
                        let level = at(0.5 * (p + q)).x;
                        if level <= from {
                            0.0
                        } else if level >= to {
                            (to - from) * up
                        } else {
                            let (sp, cp) = fmath::sin_cos(2.0 * p);
                            let (sq, cq) = fmath::sin_cos(2.0 * q);
                            let (turn, wave) = (q - p, 0.5 * (sq - sp));
                            (mid.x - from) * up + 0.5 * c.x * s.y * (turn + wave)
                                - 0.5 * s.x * c.y * (turn - wave)
                                - 0.25 * (s.x * s.y - c.x * c.y) * (cq - cp)
                        }
                    })
                    .sum()
            }
        }
    }
}

/// A corner to be read: its sides, the profile, what is cut there.
pub(super) struct Asked {
    /// Its number.
    pub(super) name: usize,
    pub(super) corner: Corner,
    pub(super) outline: Outline,
    /// How far each run is swept straight on past its side's far end, to the corner there;
    /// `None` where the path ends.
    pub(super) past: [Option<f64>; 2],
    /// The boxes the two runs are cut by.
    pub(super) cuts: [Cut; 2],
    /// By side, the corner at its far end, where that is known in this one's plane.
    pub(super) far: [Option<Far>; 2],
    /// By side, whether the corner at its far end is cut on its locus and no box is known to hold
    /// what that takes: the side's run holds nothing for sure.
    pub(super) far_on_locus: [bool; 2],
    /// By side, what the far corner there leaves of the run swept straight on past it.
    pub(super) tips: [Option<Tip>; 2],
    /// The path's runs in order, `None` for one not known in this corner's plane, and whether the
    /// last meets the first; none are given of a path of many pieces.
    pub(super) runs: Vec<Option<Run>>,
    pub(super) closed: bool,
    /// Which of them the two sides are of.
    pub(super) own: [usize; 2],
}

/// What another corner's cut takes of a run, in the plane of the corner read.
#[derive(Clone, Debug)]
pub(super) enum Taken {
    /// Cut on its plane: the box.
    Box(Cut),
    /// Cut on its locus: the outline of what it takes, as a polygon, and how far the one may
    /// stray from the other. What the two cuts of a corner take has no common inside, as with
    /// boxes: up to the locus' end one is on either side of it, and farther in each lies on its
    /// own side's run between the corner and the foot of that end, square to it.
    Outline { points: Rc<[Vec2]>, stray: f64 },
}

impl Taken {
    /// What a disc round `p` of radius `e` has to do with it.
    fn lies(&self, p: Vec2, e: f64) -> Lies {
        let (points, stray) = match self {
            Self::Box(cut) => return in_box(cut, p, e),
            Self::Outline { points, stray } => (points, stray),
        };
        let (mut near, mut inside) = (f64::INFINITY, false);
        for (&a, &b) in points.iter().zip(points.iter().cycle().skip(1)) {
            let (along, to) = (b - a, p - a);
            // From `a`, not from the nearest point itself, which far from the origin is known no
            // better than its coordinates; and where a product is past the largest double it isn't
            // known at all.
            let (_, share) =
                scx_num::line::nearest_on_segment_2d(p.to_point(), a.to_point(), b.to_point());
            let off = (to - along * share).length();
            if ![along.dot(along), to.dot(along), off]
                .iter()
                .all(|x| x.is_finite())
            {
                return Lies::Unsure;
            }
            near = near.min(off);
            if (a.y > p.y) != (b.y > p.y) && p.x < a.x + along.x * (to.y / along.y) {
                inside = !inside;
            }
        }
        Lies::within(if inside { near } else { -near }, e + stray)
    }

    /// The edges it is read by.
    fn edges(&self) -> usize {
        match self {
            Self::Box(_) => 1,
            Self::Outline { points, .. } => points.len(),
        }
    }
}

/// A run between two corners of the path, in the plane of the corner read.
#[derive(Clone, Debug)]
pub(super) struct Run {
    pub(super) steps: Vec<Step>,
    /// By end, the corner there; `None` where the path ends or the corner's cut is not known.
    pub(super) ends: [Option<RunEnd>; 2],
}

/// What becomes of a run at one of its ends.
#[derive(Clone, Debug)]
pub(super) struct RunEnd {
    /// What it is cut by there.
    pub(super) cut: Taken,
    /// How far past the corner it is swept straight on.
    pub(super) lead: f64,
    /// Whether the corner keeps the run's own pieces whole and cuts only what is past them.
    pub(super) kept: bool,
}

/// The corner at the far end of a side, seen from the near one.
#[derive(Clone, Debug)]
pub(super) struct Far {
    /// What the side's run is cut by there, and what the next run is.
    pub(super) cuts: [Taken; 2],
    /// The next run's first piece, going away; how far along it no later corner's cut comes.
    pub(super) next: Step,
    pub(super) to: f64,
    /// How far before that corner the next run starts, straight.
    pub(super) lead: f64,
}

impl Asked {
    /// How many pieces its sides and the path's runs have.
    fn steps(&self) -> usize {
        let runs = self.runs.iter().flatten().map(|r| {
            let ends = r.ends.iter().flatten().map(|e| e.cut.edges());
            3 * r.steps.len() + 2 + ends.sum::<usize>()
        });
        let far = self.far.iter().flatten().flat_map(|f| &f.cuts);
        self.corner.sides.iter().map(Vec::len).sum::<usize>()
            + runs.sum::<usize>()
            + far.map(Taken::edges).sum::<usize>()
    }
}

/// How far along a side the feet of its points at a level stand, where the plane cuts them and
/// where the locus does.
#[derive(Clone, Copy, Debug)]
struct Feet {
    flat: Between,
    locus: Between,
}

impl Step {
    /// The greatest size in a place of the piece.
    fn size(&self) -> f64 {
        self.from.length()
            + self
                .round
                .map_or(0.0, |r| 2.0 * r.radius + r.centre.length())
    }

    /// The place along the curve moved `level` in from the piece where `off` goes from under
    /// zero to over it, near `at`: between two where its sign is certain, `off` being worked out
    /// to [`ROUND`] of the sizes in it. `None` where no two are near.
    fn bracket(
        &self,
        at: f64,
        level: f64,
        size: f64,
        off: impl Fn(Vec2) -> f64,
    ) -> Option<Between> {
        let size = size + self.size() + at.abs() + level.abs() + 1.0;
        let sure = ROUND * size;
        let far = |sign: f64| {
            let mut by = sure;
            while by <= 1e-4 * size {
                let s = at + sign * by;
                if sign * off(self.place(s, level)) > sure {
                    return Some(s);
                }
                by *= 4.0;
            }
            None
        };
        Some(Between::of(far(-1.0)?, far(1.0)?).at_least(0.0))
    }
}

/// A corner read by levels.
struct ByLevel<'a> {
    asked: &'a Asked,
    halving: Vec2,
    /// The locus, for a profile that reaches inside the corner.
    locus: Option<Locus>,
    /// The first piece of each side, a straight side carried on as far as it is swept.
    first: [Step; 2],
    /// How long a side is where the path ends with it.
    own: [f64; 2],
    /// The angle between each side and the plane at the corner.
    half: Between,
    stop: &'a Stop,
}

/// A part of what is read, with the loss it may hold.
struct Part {
    /// Which of the corners asked.
    of: usize,
    what: What,
    loss: Between,
}

enum What {
    /// Levels inside the corner, with the feet on both sides at each of the two.
    Slab([f64; 2], [[Feet; 2]; 2]),
    /// Levels of the arc first on this side, for what the cutter takes where it comes back.
    Back(usize, [f64; 2]),
    Cell(Cell),
    /// A bound that halving does not narrow.
    Bound,
}

impl PartialEq for Part {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Part {}
impl PartialOrd for Part {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Part {
    fn cmp(&self, o: &Self) -> Ordering {
        self.loss.doubt().total_cmp(&o.loss.doubt())
    }
}

/// How much of its length a curve of bend `k` keeps moved in by some `levels`.
fn shrink(k: f64, [from, to]: [f64; 2]) -> Between {
    let at = |d: f64| Between::of(1.0, 1.0).less(Between::of(k, k).times(Between::of(d, d)));
    at(from).hull(at(to)).at_least(0.0)
}

/// The range of the cotangent over angles up to a right angle; no bound from 0 down.
fn cot(a: Between) -> Between {
    let of = |x: f64| {
        if x <= 0.0 {
            f64::INFINITY
        } else {
            let (sin, cos) = fmath::sin_cos(x.min(FRAC_PI_2));
            cos / sin
        }
    };
    Between {
        least: (of(a.most) * (1.0 - ROUND)).max(0.0),
        most: of(a.least) * (1.0 + ROUND),
    }
}

impl<'a> ByLevel<'a> {
    /// `None` where the locus is not known as far in as the profile reaches, if that is over the
    /// `zone` ([`ByLevel::strip`]).
    fn new(asked: &'a Asked, zone: f64, stop: &'a Stop) -> Result<Option<Self>, Stopped> {
        let [_, inner] = asked.outline.reach;
        let locus = if inner > 0.0 {
            asked.corner.locus_to(inner, asked.past, zone)
        } else {
            None
        };
        stop.check()?;
        Ok(if locus.is_none() && inner > zone {
            None
        } else {
            Self::on(asked, locus, stop)
        })
    }

    fn on(asked: &'a Asked, locus: Option<Locus>, stop: &'a Stop) -> Option<Self> {
        let halving = asked.corner.halving()?;
        let long = |side: &[Step]| side.iter().map(|s| s.length).sum::<f64>();
        let carried = |side: &[Step], past: Option<f64>| {
            let mut s = *side.first()?;
            if side.iter().all(|s| s.round.is_none()) {
                s.length = long(side) + past.unwrap_or(f64::INFINITY);
            }
            Some(s)
        };
        let own = |side: &[Step], past: Option<f64>| match past {
            None => long(side),
            Some(_) => f64::INFINITY,
        };
        let [a, b] = &asked.corner.sides;
        let [p, q] = asked.past;
        let first = [carried(a, p)?, carried(b, q)?];
        let [s, _] = &first;
        let half = fmath::atan2(s.normals()[0].dot(halving), s.ways[0].dot(halving));
        Some(Self {
            asked,
            halving,
            locus,
            own: [own(a, p), own(b, q)],
            first,
            half: Between::about(half, ROUND),
            stop,
        })
    }

    /// `None` where a foot is not known on the first piece of its side.
    fn feet(&self, level: f64) -> Option<[Feet; 2]> {
        let none = Feet {
            flat: Between::ZERO,
            locus: Between::ZERO,
        };
        if level <= 0.0 {
            return Some([none; 2]);
        }
        let [a, b] = &self.first;
        let [p, q] = self.locus.as_ref()?.feet(level, &self.first)?;
        let foot = |s: &Step, other: &Step, on: f64| {
            let way = self.halving.cross(s.ways[0]).signum();
            Some(Feet {
                // on the other side of the plane before its foot, on its own past it
                flat: s.bracket(s.crossed(self.halving, level)?, level, 0.0, |z| {
                    way * self.halving.cross(z)
                })?,
                // nearer to the other side before its foot, farther past it
                locus: s.bracket(on, level, other.size(), |z| other.level(z) - level)?,
            })
        };
        Some([foot(a, b, p)?, foot(b, a, q)?])
    }

    /// How much longer a piece of curve the plane takes than the locus between two levels.
    fn longer(&self, levels: [f64; 2], [p, q]: [&[Feet; 2]; 2]) -> Between {
        let [from, to] = levels;
        let mut plain = Between::ZERO;
        let (mut at_from, mut at_to) = (Between::ZERO, Between::ZERO);
        let mut slope = Between::ZERO;
        // the angle between the two sides at the locus' feet
        let mut between = self.half.plus(self.half);
        let mut free = true;
        for (((s, own), p), q) in self.first.iter().zip(self.own).zip(p).zip(q) {
            let k = s.bend();
            let off = |f: &Feet, level: f64| {
                f.flat
                    .capped(own)
                    .less(f.locus.capped(own))
                    .times(shrink(k, [level; 2]))
            };
            at_from = at_from.plus(off(p, from));
            at_to = at_to.plus(off(q, to));
            let (flat, on) = (p.flat.hull(q.flat), p.locus.hull(q.locus));
            free &= flat.most <= own && on.most <= own;
            let kept = shrink(k, levels);
            plain = plain
                .plus(flat.capped(own).times(kept))
                .less(on.capped(own).times(kept));
            let turned = |s: Between| s.times(Between::of(-k, -k));
            slope = slope
                .plus(cot(self.half.plus(turned(flat))))
                .plus(turned(flat.less(on)));
            between = between.plus(turned(on));
        }
        let c = cot(between.times(Between::of(0.5, 0.5)));
        slope = slope.less(c).less(c);
        if !(free && slope.is_finite()) {
            return plain;
        }
        // as far off as its slope over the slab lets it go from either end
        let gone = slope
            .hull(Between::ZERO)
            .times(Between::about(to - from, 0.0));
        plain
            .narrowed(at_from.plus(gone))
            .narrowed(at_to.less(gone))
    }

    /// What the cutter of the run on `side` takes, between two levels, of the arc first there
    /// where it has crossed the plane and comes back, on the arc's nearer half.
    fn back(&self, side: usize, [from, to]: [f64; 2]) -> Between {
        let (Some(first), Some(cut)) = (self.first.get(side), self.asked.cuts.get(side)) else {
            return Between::ZERO;
        };
        let Some(r) = first.round else {
            return Between::ZERO;
        };
        let radius = Between::of(r.radius, r.radius).times(shrink(first.bend(), [from, to]));
        let spoke = first.from - r.centre;
        let half = 0.5 * r.turn.abs();
        // by side of the box, the angles along the arc out of it: about their middle, no less
        // and no more than so far to either side
        let out = cut.map(|(n, most)| {
            let on = n.dot(r.centre);
            let long = n.length();
            let q = Between::about(
                (most - on) / long,
                ROUND * (most.abs() + r.centre.length() * long + r.radius) / long,
            );
            let middle = fmath::atan2(spoke.cross(n), spoke.dot(n)) * r.turn.signum();
            // the farther off the side, the less is out of it
            let wide = |q: f64, radius: f64| {
                if q >= radius {
                    0.0
                } else if q <= -radius {
                    PI
                } else {
                    fmath::acos(q / radius)
                }
            };
            let ends = [radius.least, radius.most];
            Between {
                least: ends.map(|r| wide(q.most, r)).into_iter().fold(PI, f64::min) - ROUND,
                most: ends
                    .map(|r| wide(q.least, r))
                    .into_iter()
                    .fold(0.0, f64::max)
                    + ROUND,
            }
            .at_least(0.0)
            .pair(middle)
        });
        // the last side of the box is the plane: the arc is out of it from its foot there to
        // where it comes back
        let [a, b, c, (middle, past)] = out;
        let taken = |start: f64, of: fn(Between) -> f64| {
            let mut gone: Vec<(f64, f64)> = [a, b, c]
                .into_iter()
                .flat_map(|(m, w)| [-TAU, 0.0, TAU].map(|k| (m - of(w) + k, m + of(w) + k)))
                .collect();
            gone.sort_by(|x, y| x.0.total_cmp(&y.0));
            let (mut at, mut all) = (start.max(0.0), 0.0);
            for (x, y) in gone {
                all += (x.min(half) - at).max(0.0);
                at = at.max(y);
            }
            all + (half - at).max(0.0)
        };
        let least = taken(middle.max(0.0) + past.most, |w| w.most) - ROUND;
        let most = taken(middle.max(0.0) + past.least, |w| w.least);
        Between {
            least: least.max(0.0),
            most: if most > 0.0 { most + ROUND } else { 0.0 },
        }
        .times(radius)
    }

    fn slab(&self, levels: [f64; 2], feet: &[[Feet; 2]; 2]) -> Result<Between, Stopped> {
        let [p, q] = feet;
        let area = self.asked.outline.between(levels, self.stop)?;
        Ok(self.longer(levels, [p, q]).size().times(area))
    }

    fn taken_back(&self, side: usize, levels: [f64; 2]) -> Result<Between, Stopped> {
        let long = self.back(side, levels);
        if long.most <= 0.0 {
            return Ok(Between::ZERO);
        }
        Ok(long.times(self.asked.outline.between(levels, self.stop)?))
    }

    /// No less than the plane and the locus can part by between two levels, wherever the locus
    /// runs: all the two sides' runs have there.
    fn strip(&self, levels: [f64; 2]) -> Result<Between, Stopped> {
        let sides = self.asked.corner.sides.iter().zip(self.asked.past);
        let long = sides.fold(Between::ZERO, |long, (side, past)| {
            let past = past.unwrap_or(0.0);
            side.iter()
                .map(|s| stretch(s, levels).times(Between::of(s.length, s.length)))
                .fold(long.plus(Between::of(past, past)), Between::plus)
        });
        let area = self.asked.outline.between(levels, self.stop)?;
        Ok(long.times(area).hull(Between::ZERO))
    }

    /// The first parts to read; `None` where the feet are not known, if the profile reaches
    /// farther in than the `zone`.
    fn parts(&self, of: usize, zone: f64) -> Result<Option<Vec<Part>>, Stopped> {
        let [outer, inner] = self.asked.outline.reach;
        let mut out = Vec::new();
        let levels = [outer.max(0.0), inner];
        if levels[0] < levels[1] {
            let (loss, what) = match self.feet(levels[0]).zip(self.feet(inner)) {
                Some((p, q)) => (self.slab(levels, &[p, q])?, What::Slab(levels, [p, q])),
                None if inner <= zone => (self.strip(levels)?, What::Bound),
                None => return Ok(None),
            };
            out.push(Part { of, what, loss });
        }
        let zero = 0.0f64.clamp(outer, inner);
        for side in 0..2 {
            for levels in [[outer, zero], [zero, inner]] {
                if levels[0] < levels[1] {
                    out.push(Part {
                        of,
                        loss: self.taken_back(side, levels)?,
                        what: What::Back(side, levels),
                    });
                }
            }
        }
        Ok(Some(out))
    }

    /// No less than the volume the corner takes of the profile's area times the path's length.
    /// Where the feet are not known, all there is up to `zone`, as in [`Self::parts`].
    fn taken(&self, zone: f64) -> Result<f64, Stopped> {
        let [outer, inner] = self.asked.outline.reach;
        let least = outer.max(0.0);
        if inner <= least {
            return Ok(0.0);
        }
        if self.locus.is_none() {
            return Ok(self.strip([least, inner])?.most);
        }
        let step = (inner - least) / f64::from(COARSE);
        let mut all = Between::ZERO;
        for k in 1..=COARSE {
            let to = least + step * f64::from(k);
            let levels = [to - step, to];
            // the feet go away from the corner: farthest at the inner level
            let Some(feet) = self.feet(to.min(inner)) else {
                return Ok(if inner <= zone {
                    self.strip([least, inner])?.most
                } else {
                    f64::INFINITY
                });
            };
            let long = self.first.iter().zip(self.own).zip(&feet).fold(
                Between::ZERO,
                |long, ((s, own), f)| {
                    let foot = f.flat.hull(f.locus).capped(own);
                    long.plus(foot.times(shrink(s.bend(), levels)))
                },
            );
            all = all.plus(long.times(self.asked.outline.between(levels, self.stop)?));
        }
        Ok(all.most)
    }
}

impl Between {
    const fn pair(self, with: f64) -> (f64, Self) {
        (with, self)
    }
}

/// A part of a side's band: along the piece and in from it.
#[derive(Clone, Copy, Debug)]
struct Cell {
    side: usize,
    step: usize,
    along: [f64; 2],
    levels: [f64; 2],
}

impl Cell {
    /// Its two halves, across its longer side.
    fn halves(self, step: &Step) -> [Self; 2] {
        let ([s0, s1], [d0, d1]) = (self.along, self.levels);
        if (s1 - s0) * stretch(step, self.levels).most > d1 - d0 {
            let m = 0.5 * (s0 + s1);
            [[s0, m], [m, s1]].map(|along| Self { along, ..self })
        } else {
            let m = 0.5 * (d0 + d1);
            [[d0, m], [m, d1]].map(|levels| Self { levels, ..self })
        }
    }
}

/// How long the curves moved to some `levels` of a piece are, of its own length; one past the
/// centre of an arc runs the other way.
fn stretch(step: &Step, levels: [f64; 2]) -> Between {
    let [a, b] = levels.map(|l| 1.0 - step.bend() * l);
    let least = if (a < 0.0) == (b < 0.0) {
        a.abs().min(b.abs())
    } else {
        0.0
    };
    Between {
        least: least * (1.0 - ROUND),
        most: a.abs().max(b.abs()) * (1.0 + ROUND),
    }
}

/// What a disc round a cell has to do with a set of points.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lies {
    In,
    Out,
    Unsure,
}

impl Lies {
    /// For a disc of radius `e` whose middle is `inside` within a border.
    fn within(inside: f64, e: f64) -> Self {
        if inside >= e {
            Self::In
        } else if inside < -e {
            Self::Out
        } else {
            Self::Unsure
        }
    }
}

/// A stretch of a side's band: its piece, from where to where along it, and the levels.
struct Band {
    step: Step,
    along: [f64; 2],
    levels: [f64; 2],
    /// For the straight run up to the corner outside it: how far before the corner the plane
    /// cuts it, by its level.
    lead: Option<f64>,
}

impl Band {
    /// No less than how long it is at any of its levels.
    fn long(&self) -> f64 {
        let [from, to] = self.along;
        match self.lead {
            // straight from the plane to the corner
            Some(lean) => lean * (-self.levels[0]).max(0.0) * (1.0 + ROUND),
            None => (stretch(&self.step, self.levels).most * (to - from)).next_up(),
        }
    }

    /// Of a disc not over the arc's centre, the angle from the middle of the stretch, how far the
    /// disc is seen to either side, and half the stretch's own angle.
    fn turned(&self, r: Round, p: Vec2, e: f64) -> Option<[f64; 3]> {
        let [from, to] = self.along;
        let (u, v) = (self.step.from - r.centre, p - r.centre);
        let far = v.length();
        if far <= e {
            return None;
        }
        let turned = fmath::atan2(u.cross(v), u.dot(v)) * r.turn.signum();
        let (mid, half) = (0.5 * (from + to) / r.radius, 0.5 * (to - from) / r.radius);
        let t = wrap_angle(turned - mid);
        Some([t, fmath::asin(e / far), half])
    }

    /// Whether the disc has no point of the band for sure: one round the back of an arc is past an
    /// end of it, though not told which.
    fn clear(&self, p: Vec2, e: f64) -> bool {
        self.lies(p, e, self.levels).contains(&Lies::Out)
            || self.step.round.is_some_and(|r| {
                self.turned(r, p, e)
                    .is_some_and(|[t, seen, half]| t.abs() - seen > half + ROUND)
            })
    }

    /// Whether the disc of radius `e` about `p` lies past the start of the stretch, before its
    /// end, and between the levels `outer` and `inner`.
    fn lies(&self, p: Vec2, e: f64, [outer, inner]: [f64; 2]) -> [Lies; 3] {
        let [from, to] = self.along;
        let level = self.step.level(p);
        let within = match (
            Lies::within(level - outer, e),
            Lies::within(inner - level, e),
        ) {
            (Lies::In, Lies::In) => Lies::In,
            (Lies::Out, _) | (_, Lies::Out) => Lies::Out,
            _ => Lies::Unsure,
        };
        let Some(r) = self.step.round else {
            let on = (p - self.step.from).dot(self.step.ways[0]);
            let start = match self.lead {
                Some(lean) => Lies::within(on - lean * level, e * (1.0 + lean)),
                None => Lies::within(on - from, e),
            };
            return [start, Lies::within(to - on, e), within];
        };
        let Some([t, seen, half]) = self.turned(r, p, e) else {
            return [Lies::Unsure, Lies::Unsure, within];
        };
        // a disc opposite the middle may be past either end
        if t.abs() + seen >= PI && half < PI {
            return [Lies::Unsure, Lies::Unsure, within];
        }
        [
            Lies::within(t + half, seen),
            Lies::within(half - t, seen),
            within,
        ]
    }
}

/// Whether the disc of radius `e` about `p` lies in `cut`.
fn in_box(cut: &Cut, p: Vec2, e: f64) -> Lies {
    let far = cut
        .iter()
        .map(|&(n, most)| n.dot(p) - most)
        .fold(f64::NEG_INFINITY, f64::max);
    Lies::within(-far, e)
}

/// Whether the disc of radius `e` about `p` lies in `bands`, one going on where the one before
/// ends: in one after another, each up to the end the disc reaches over. With `levels`, in the
/// pieces of the side alone, as if they were as wide. `past` for a point known to lie past the
/// plane halving the corner, on the bands' side of it: there it is past the start of the first
/// piece, or of the straight run outside the corner.
fn in_chain(bands: &[Band], p: Vec2, e: f64, levels: Option<[f64; 2]>, past: bool) -> Lies {
    in_rows(bands, p, e, levels, past, ALL)
}

/// Any level.
const ALL: Kept<'static> = Kept {
    levels: [f64::NEG_INFINITY, f64::INFINITY],
    gaps: &[],
};

/// [`in_chain`], each band kept to `rows`.
fn in_rows(
    bands: &[Band],
    p: Vec2,
    e: f64,
    levels: Option<[f64; 2]>,
    past: bool,
    rows: Kept<'_>,
) -> Lies {
    let mut clear = true;
    let Some(first) = bands.iter().find(|b| b.lead.is_none()) else {
        return Lies::Unsure;
    };
    // whether the disc's part before the stretch's start is held by those before it
    let mut on = false;
    for b in bands {
        if levels.is_some() && b.lead.is_some() {
            continue;
        }
        let [outer, inner] = levels.unwrap_or(b.levels);
        let kept = [outer.max(rows.levels[0]), inner.min(rows.levels[1])];
        let [mut start, end, mut within] = b.lies(p, e, kept);
        if within == Lies::In && rows.broken(b.step.level(p), e) {
            within = Lies::Unsure;
        }
        if past && start == Lies::Unsure && core::ptr::eq(b, first) {
            start = Lies::In;
        }
        clear &= [start, end, within].contains(&Lies::Out);
        let from = start == Lies::In || (on && start == Lies::Unsure);
        on = false;
        if from && within == Lies::In {
            match end {
                Lies::In => return Lies::In,
                Lies::Unsure => on = true,
                Lies::Out => {}
            }
        }
    }
    if clear { Lies::Out } else { Lies::Unsure }
}

/// A corner read in its plane.
struct InPlane<'a> {
    asked: &'a Asked,
    /// Each side's band: the straight run up to the corner outside it, the pieces and, where the
    /// corner at the far end is known, the straight run on past it; else no farther than that
    /// corner's cut may come.
    bands: [Vec<Band>; 2],
    /// The next run's past each side's far corner: straight up to it, then its first piece.
    next: [Vec<Band>; 2],
    /// The straight run on past each side's far end.
    beyond: [Option<Step>; 2],
    /// The path's runs: the pieces with the straight run on past the start, past the end, and
    /// alone.
    runs: Vec<Option<[Vec<Band>; 3]>>,
    /// What a distance may be off by.
    slack: f64,
    /// No less than what the runs hold less at some heights than at others: a point given to a
    /// run is given to it at all heights, and the profile leaves out some of its box.
    missed: f64,
    /// What is known of the profile's rows, where it is read by them.
    rows: Option<&'a Rows>,
    /// Whether what this corner's cut takes of the first piece of a side inside the corner is all
    /// held by the other side's ([`InPlane::turned_onto`]).
    onto: [bool; 2],
    stop: &'a Stop,
}

impl<'a> InPlane<'a> {
    /// `None` where the profile reaches past the centre of an arc next to the corner. By rows
    /// where `rows` is given.
    fn new(asked: &'a Asked, zone: f64, rows: Option<&'a Rows>, stop: &'a Stop) -> Option<Self> {
        let reach @ [outer, inner] = asked.outline.reach;
        let halving = asked.corner.halving()?;
        let mut size = 1.0 + inner.abs() + outer.abs();
        let mut read = |side: &[Step], past: Option<f64>, far: Option<&Far>| {
            let first = side.first()?;
            if first
                .round
                .is_some_and(|r| r.toward > 0.0 && inner > r.radius + zone)
            {
                return None;
            }
            let (way, n) = (first.ways[0], first.normals()[0]);
            let mut bands = vec![Band {
                step: Step {
                    round: None,
                    ways: [way; 2],
                    ..*first
                },
                along: [f64::NEG_INFINITY, 0.0],
                levels: [outer, 0.0],
                lead: Some((way.dot(halving) / n.dot(halving)).abs()),
            }];
            for (k, step) in side.iter().enumerate() {
                size += step.size() + step.length;
                // the far corner's cut, where it is not known, takes no more of a line than that
                // run is swept on past it, and no more of an arc than its half there
                let to = match (past.filter(|_| far.is_none()), step.round) {
                    (Some(past), None) if k + 1 == side.len() => step.length - past,
                    (Some(_), Some(_)) if k + 1 == side.len() => 0.5 * step.length,
                    _ => step.length,
                };
                if to > 0.0 {
                    bands.push(Band {
                        step: *step,
                        along: [0.0, to],
                        levels: reach,
                        lead: None,
                    });
                }
            }
            let beyond = side
                .last()
                .zip(past.filter(|p| *p > zone))
                .map(|(s, past)| s.beyond(past));
            let mut next = Vec::new();
            if let (Some(far), Some(on)) = (far, beyond) {
                bands.push(Band {
                    step: on,
                    along: [0.0, on.length],
                    levels: reach,
                    lead: None,
                });
                let first = far.next;
                size += first.size() + first.length;
                next.push(Band {
                    step: Step {
                        round: None,
                        ways: [first.ways[0]; 2],
                        ..first
                    },
                    along: [-far.lead, 0.0],
                    levels: reach,
                    lead: None,
                });
                next.push(Band {
                    step: first,
                    along: [0.0, far.to],
                    levels: reach,
                    lead: None,
                });
            }
            Some((bands, next, beyond))
        };
        let [a, b] = &asked.corner.sides;
        let [p, q] = asked.past;
        let [f, g] = &asked.far;
        let ((a, m, p), (b, n, q)) = (read(a, p, f.as_ref())?, read(b, q, g.as_ref())?);
        let band = |step: Step, along: [f64; 2]| Band {
            step,
            along,
            levels: reach,
            lead: None,
        };
        let runs = asked.runs.iter().map(|run| {
            let Run { steps, ends } = run.as_ref()?;
            let (first, last) = (steps.first()?, steps.last()?);
            let own = || steps.iter().map(|s| band(*s, [0.0, s.length]));
            let mut start = Vec::with_capacity(steps.len() + 1);
            if let Some(e) = &ends[0] {
                let on = Step {
                    round: None,
                    ways: [first.ways[0]; 2],
                    ..*first
                };
                start.push(band(on, [-e.lead, 0.0]));
            }
            start.extend(own());
            let mut end: Vec<Band> = own().collect();
            if let Some(e) = &ends[1] {
                end.push(band(last.beyond(e.lead), [0.0, e.lead]));
            }
            for s in steps {
                size += s.size() + s.length;
            }
            Some([start, end, own().collect()])
        });
        let runs: Vec<Option<[Vec<Band>; 3]>> = runs.collect();
        let (bands, next) = ([a, b], [m, n]);
        let long: f64 = bands
            .iter()
            .chain(&next)
            .chain(runs.iter().flatten().flatten())
            .flatten()
            .map(Band::long)
            .sum();
        let slack = 10.0 * ROUND * size;
        // what the plane takes of a straight run inside the corner is, at the level d, between the
        // corner, the point d over it and the plane's foot. On a turn of no more than a right angle
        // those are at levels of the other side from 0 to d, so a row that holds d has them, and no
        // farther along it than the farther of the last two
        let gaps = rows.is_some_and(|r| !r.gaps.is_empty());
        let onto = if let ([s, ..], [t, ..]) = (
            asked.corner.sides[0].as_slice(),
            asked.corner.sides[1].as_slice(),
        ) && s.round.is_none()
            && t.round.is_none()
            && !gaps
            && outer <= 0.0
            && s.ways[0].dot(t.ways[0]) <= ROUND
        {
            let foot = s.ways[0].dot(halving) / s.normals()[0].dot(halving);
            let reach = inner * foot.max(s.ways[0].cross(t.ways[0]).abs());
            [t, s].map(|o| reach <= o.length + slack)
        } else {
            [false; 2]
        };
        // (each of the two may be off by the slack along and across)
        let strips = 4.0 * slack * (inner - outer + slack) * asked.outline.height;
        Some(Self {
            asked,
            runs,
            bands,
            next,
            beyond: [p, q],
            slack,
            missed: (long * rows.map_or(asked.outline.missing, |r| r.loose * (inner - outer))
                + strips)
                * (1.0 + SUMS),
            rows,
            onto,
            stop,
        })
    }

    /// The piece a cell is of: past a side's last one what it is swept straight on.
    fn step(&self, c: &Cell) -> Option<&Step> {
        let steps = self.asked.corner.sides.get(c.side)?;
        if c.step == steps.len() {
            return self.beyond.get(c.side)?.as_ref();
        }
        steps.get(c.step)
    }

    /// Whether the disc lies in what is left of the runs past the corner on `side`: in that
    /// side's band where the far corner's box does not come, in the next run's where its own
    /// does not, or in both, for of the two boxes one is on either side of that corner's plane.
    /// `cut` asks for those of its points alone that this corner's cut takes from the other run.
    /// A run holds no more than the levels `rows`; short of [`ALL`] only `In` says anything.
    fn held(&self, side: usize, p: Vec2, e: f64, cut: bool, rows: Kept<'_>) -> Lies {
        let (Some(bands), Some(next), Some(far)) = (
            self.bands.get(side),
            self.next.get(side),
            self.asked.far.get(side),
        ) else {
            return Lies::Unsure;
        };
        let here = in_rows(bands, p, e, None, cut, rows);
        if self.asked.far_on_locus.get(side).is_none_or(|l| *l) && here != Lies::Out {
            return Lies::Unsure;
        }
        let Some(far) = far else {
            // a band kept short of a far corner that is not known tells of no point outside it
            let short = self.beyond.get(side).is_none_or(Option::is_some);
            return if short && here == Lies::Out {
                Lies::Unsure
            } else {
                here
            };
        };
        let past = in_rows(next, p, e, None, false, rows);
        let [own, others] = far.cuts.each_ref().map(|c| c.lies(p, e));
        if (here == Lies::In && (own == Lies::Out || past == Lies::In))
            || (past == Lies::In && others == Lies::Out)
        {
            Lies::In
        } else if here == Lies::Out && past == Lies::Out {
            Lies::Out
        } else {
            Lies::Unsure
        }
    }

    /// Whether the disc lies in what is left of the path's runs but the one `side` is of. Two that
    /// meet at a corner hold together what is in both, for of their boxes one is on either side
    /// of the plane there.
    /// As [`InPlane::held`] of the levels `rows`.
    fn elsewhere_held(&self, side: usize, p: Vec2, e: f64, rows: Kept<'_>) -> Lies {
        let own = self.asked.own.get(side).copied();
        let mut out = true;
        // whether the disc is in the run before, on past its end, but for its box there; and the
        // same of the first run at its start
        let (mut before, mut first) = (false, false);
        for (k, (run, bands)) in self.asked.runs.iter().zip(&self.runs).enumerate() {
            let (Some(run), Some(bands), false) = (run, bands, own == Some(k)) else {
                before = false;
                continue;
            };
            let [clear0, clear1] = run
                .ends
                .each_ref()
                .map(|end| end.as_ref().is_none_or(|c| c.cut.lies(p, e) == Lies::Out));
            // a box at a corner that keeps the runs whole takes only of the straight end there
            let [kept0, kept1] = run
                .ends
                .each_ref()
                .map(|end| end.as_ref().is_some_and(|c| c.kept));
            let [whole0, whole1] = [clear0 || kept0, clear1 || kept1];
            let [start, end, alone] = bands;
            let within = |chain: &[Band]| in_rows(chain, p, e, None, false, rows);
            let (on_start, on_end) = (within(start), within(end));
            out &= on_start == Lies::Out && on_end == Lies::Out;
            let at_start = on_start == Lies::In && whole1;
            let at_end = on_end == Lies::In && whole0;
            if (at_start && (clear0 || before))
                || (at_end && clear1)
                || (whole0 && whole1 && within(alone) == Lies::In)
            {
                return Lies::In;
            }
            before = at_end;
            if k == 0 {
                first = at_start;
            }
        }
        if self.asked.closed && self.runs.len() > 1 && before && first {
            Lies::In
        } else if out {
            Lies::Out
        } else {
            Lies::Unsure
        }
    }

    /// Whether all points of the disc that this corner's cut takes, at least `level` in from their
    /// own side, are nearer to the other `side`, or else held by what is left of its run.
    fn nearer(&self, side: usize, p: Vec2, e: f64, level: f64) -> bool {
        let Some(bands) = self.bands.get(side) else {
            return false;
        };
        let [outer, inner] = self.asked.outline.reach;
        if level <= 0.0 {
            return false;
        }
        let whole = self
            .asked
            .far
            .get(side)
            .and_then(Option::as_ref)
            .is_none_or(|f| f.cuts[0].lies(p, e) == Lies::Out)
            && self.asked.far_on_locus.get(side).is_some_and(|l| !l);
        // (by rows, what is held farther in than it was cut is told by [`InPlane::read_rows`])
        in_chain(bands, p, e, Some([-level, level]), true) == Lies::In
            || (whole
                && self.rows.is_none()
                && in_chain(bands, p, e, Some([outer.min(-level), inner]), true) == Lies::In)
    }

    /// Whether a point of the disc, no more than `level` in from its own side, may be nearer to
    /// the other one, `side`, on the far side of that one's band, or beside the straight run on
    /// past its end.
    fn astray(&self, side: usize, p: Vec2, e: f64, level: f64) -> bool {
        if level <= 0.0 {
            return false;
        }
        let near = |step: &Step| {
            let band = Band {
                step: *step,
                along: [0.0, step.length],
                levels: [-level, level],
                lead: None,
            };
            !band.clear(p, e)
        };
        let [outer, _] = self.asked.outline.reach;
        self.asked
            .corner
            .sides
            .get(side)
            .is_none_or(|steps| steps.iter().any(|s| near(s) && s.level(p) - e < outer))
            || self
                .beyond
                .get(side)
                .and_then(Option::as_ref)
                .is_some_and(near)
    }

    /// Whether all that this corner's cut takes of a cell is held by the first piece of the other
    /// side, which the far corner there leaves whole about `p`.
    fn turned_onto(&self, c: &Cell, p: Vec2, e: f64) -> bool {
        let other = 1 - c.side;
        let far = self.asked.far.get(other).and_then(Option::as_ref);
        c.step == 0
            && c.levels[0] >= 0.0
            && self.onto.get(c.side).is_some_and(|o| *o)
            && self.asked.far_on_locus.get(other).is_some_and(|l| !l)
            && match far {
                Some(f) => f.cuts[0].lies(p, e) == Lies::Out,
                // no corner there, or one whose cut is not known
                None => self.asked.past.get(other).is_some_and(Option::is_none),
            }
    }

    /// The height of the rows that hold a cell of the `levels` and not all from `a` to `b`: those
    /// that end short of `b` on the inside, or of `a` on the outside, but past the cell.
    fn rows_short(&self, rows: &Rows, levels: [f64; 2], [a, b]: [f64; 2]) -> Result<f64, Stopped> {
        let (own, inside) = match levels {
            [d0, _] if d0 >= 0.0 => (d0, true),
            [_, d1] => (d1, false),
        };
        // the rows there are at 0, or as far out as the cell, and fewer at `to`
        let fewer = |to: f64, this_side: bool| -> Result<f64, Stopped> {
            let from = if this_side { own } else { 0.0 };
            if to.abs() <= from.abs() {
                return Ok(0.0);
            }
            let of = |level: f64| rows.whole.reaching(level, self.stop);
            Ok((of(from)?.most - of(to)?.least).next_up().max(0.0))
        };
        Ok(fewer(a.min(0.0), !inside)? + fewer(b.max(0.0), inside)?)
    }

    /// No less than the height of the rows in which the disc about `p`, in a cell of the
    /// `levels`, is lost or one too many, by rows ([`InPlane::read`]).
    fn read_rows(
        &self,
        rows: &Rows,
        c: &Cell,
        p: Vec2,
        e: f64,
        cut: Lies,
        elsewhere: bool,
    ) -> Result<f64, Stopped> {
        if elsewhere {
            return Ok(0.0);
        }
        let [d0, d1] = c.levels;
        let other = 1 - c.side;
        // the levels all rows of the cell have
        let own = if d0 >= 0.0 {
            [0.0, (d0 - self.slack).max(0.0)]
        } else {
            [(d1 + self.slack).min(0.0), 0.0]
        };
        // the levels the disc has from each piece of the other side
        let by = e * (1.0 + SUMS) + self.slack;
        let steps = self.asked.corner.sides.get(other);
        let there: Vec<[f64; 2]> = steps
            .into_iter()
            .flatten()
            .map(|s| s.level(p))
            .map(|l| [(l - by).min(0.0), (l + by).max(0.0)])
            .collect();
        let best = |cut: bool| -> Result<f64, Stopped> {
            let mut least = f64::INFINITY;
            for &levels in core::iter::once(&own).chain(&there) {
                let kept = Kept {
                    levels,
                    gaps: &rows.gaps,
                };
                if self.held(other, p, e, cut, kept) == Lies::In {
                    least = least.min(self.rows_short(rows, c.levels, levels)?);
                }
                if least <= 0.0 {
                    break;
                }
            }
            Ok(least)
        };
        let held = best(false)?;
        if held <= 0.0 {
            return Ok(0.0);
        }
        // of the points cut none is lost ...
        let lost = if cut == Lies::Out
            || self.turned_onto(c, p, e)
            || self.nearer(other, p, e, d0 - self.slack)
        {
            0.0
        } else {
            best(true)?
        };
        // ... and of those kept none is one too many
        let extra = if cut == Lies::In {
            0.0
        } else {
            self.astray_rows(rows, other, p, e, c.levels)?
        };
        let short = held.min(lost + extra);
        let own = Kept {
            levels: own,
            gaps: &rows.gaps,
        };
        if short > 0.0 && self.elsewhere_held(c.side, p, e, own) == Lies::In {
            return Ok(0.0);
        }
        Ok(short)
    }

    /// [`InPlane::astray`] by rows: no less than the height of those in which a point of the disc
    /// that may be nearer to the other `side` is on the far side of what that side's run has, or
    /// in a hole of it.
    fn astray_rows(
        &self,
        rows: &Rows,
        side: usize,
        p: Vec2,
        e: f64,
        levels: [f64; 2],
    ) -> Result<f64, Stopped> {
        let level = levels[1] + self.slack;
        if levels[1] <= 0.0 {
            return Ok(0.0);
        }
        let near = |step: &Step| {
            let band = Band {
                step: *step,
                along: [0.0, step.length],
                levels: [-level, level],
                lead: None,
            };
            !band.clear(p, e)
        };
        let beyond = self.beyond.get(side).and_then(Option::as_ref);
        let Some(steps) = self.asked.corner.sides.get(side) else {
            return Ok(f64::INFINITY);
        };
        if beyond.is_some_and(near) {
            return Ok(f64::INFINITY);
        }
        let mut most = 0.0f64;
        for s in steps.iter().filter(|s| near(s)) {
            let there = Kept {
                levels,
                gaps: &rows.gaps,
            };
            if there.broken(s.level(p), e + self.slack) {
                return Ok(f64::INFINITY);
            }
            let out = s.level(p) - e - self.slack;
            if out < 0.0 {
                most = most.max(self.rows_short(rows, levels, [out, 0.0])?);
            }
        }
        Ok(most)
    }

    /// The loss a cell may hold, and how much of it may be cut from its run.
    fn read(&self, c: &Cell) -> Result<(Between, f64), Stopped> {
        let Some(step) = self.step(c) else {
            return Ok((Between::ZERO, 0.0));
        };
        let ([s0, s1], [d0, d1]) = (c.along, c.levels);
        let long = stretch(step, c.levels).times(Between::about(s1 - s0, 0.0));
        let wide = Between::about(d1 - d0, 0.0);
        let volume = if self.rows.is_some() {
            long.times(self.asked.outline.between(c.levels, self.stop)?)
        } else {
            long.times(wide)
                .times(Between::about(self.asked.outline.height, 0.0))
        };
        let tip = c.step == self.asked.corner.sides.get(c.side).map_or(0, Vec::len);
        if tip
            && let Some(Some(t)) = self.asked.tips.get(c.side)
            && s0 > t.slope * d0.abs().max(d1.abs()) * (1.0 + SUMS) + self.slack
        {
            // (past the far corner's plane)
            return Ok((Between::ZERO, 0.0));
        }
        let p = step.place(0.5 * (s0 + s1), 0.5 * (d0 + d1));
        // to a point of the cell half its levels in, then no farther than half its length round
        let e = 0.5 * (long.most + (d1 - d0)) + self.slack;
        // the cutter takes of the run's own piece, of an arc its nearer half
        let end = if step.round.is_some() {
            0.5 * step.length
        } else {
            step.length
        };
        let cut = if (c.step > 0 && !tip) || s0 >= end {
            Lies::Out
        } else {
            match self.asked.cuts.get(c.side).map(|cut| in_box(cut, p, e)) {
                Some(Lies::In) if s1 > end => Lies::Unsure,
                l => l.unwrap_or(Lies::Unsure),
            }
        };
        // what the far corner's cut takes of the run is told at that corner; one on its locus is
        // not told, and what it takes has to be held
        let half = c.step + 1 == self.asked.corner.sides.get(c.side).map_or(0, Vec::len)
            && (step.round.is_none() || s0 >= 0.5 * step.length);
        let elsewhere = half
            && cut == Lies::Out
            && self
                .asked
                .far
                .get(c.side)
                .and_then(Option::as_ref)
                .is_some_and(|f| {
                    matches!(f.cuts[0], Taken::Box(_)) && f.cuts[0].lies(p, e) == Lies::In
                });
        let gone = if cut == Lies::Out { 0.0 } else { volume.most };
        if let Some(rows) = self.rows {
            let short = self.read_rows(rows, c, p, e, cut, elsewhere)?;
            // (rows without end times no length is no number: all of the cell)
            let most = (long.most * wide.most * short).next_up();
            let loss = if short <= 0.0 {
                Between::ZERO
            } else {
                Between::of(0.0, most.min(volume.most))
            };
            return Ok((loss, gone));
        }
        let other = 1 - c.side;
        let held = self.held(other, p, e, false, ALL);
        let astray = || self.astray(other, p, e, d1 + self.slack);
        // of the points cut none is lost, and of those kept none is one too many
        let right = held == Lies::In
            || elsewhere
            || ((cut == Lies::Out
                || self.turned_onto(c, p, e)
                || self.held(other, p, e, true, ALL) == Lies::In
                || self.nearer(other, p, e, d0 - self.slack))
                && (cut == Lies::In || !astray()));
        let others = if right {
            Lies::In
        } else {
            self.elsewhere_held(c.side, p, e, ALL)
        };
        let loss = if others == Lies::In {
            Between::ZERO
        } else if cut == Lies::In && held == Lies::Out && others == Lies::Out && !astray() {
            volume
        } else {
            volume.hull(Between::ZERO)
        };
        Ok((loss, gone))
    }

    fn cells(&self) -> Vec<Cell> {
        let [outer, inner] = self.asked.outline.reach;
        let zero = 0.0f64.clamp(outer, inner);
        let mut out = Vec::new();
        for (side, steps) in self.asked.corner.sides.iter().enumerate() {
            for (step, s) in steps.iter().enumerate() {
                for levels in [[outer, zero], [zero, inner]] {
                    if levels[0] < levels[1] {
                        out.push(Cell {
                            side,
                            step,
                            along: [0.0, s.length],
                            levels,
                        });
                    }
                }
            }
            // the cut takes of a line all that is on its other side, of what that is swept on
            // past the far corner too; between two lines the plane is the mitre itself, and what
            // it trims there is to go (docs/12 `sector-mitred-bar-round-short`)
            let other = self.asked.corner.sides.get(1 - side);
            if other
                .and_then(|o| o.first())
                .is_some_and(|o| o.round.is_none())
            {
                continue;
            }
            let ([s], Some(on)) = (
                steps.as_slice(),
                self.beyond.get(side).and_then(Option::as_ref),
            ) else {
                continue;
            };
            let tip = self.asked.tips.get(side).copied().flatten();
            for (inside, levels) in [(false, [outer, zero]), (true, [zero, inner])] {
                if s.round.is_none()
                    && levels[0] < levels[1]
                    && tip.is_none_or(|t| t.inside == inside)
                {
                    out.push(Cell {
                        side,
                        step: 1,
                        along: [0.0, on.length],
                        levels,
                    });
                }
            }
        }
        out
    }
}

/// What the corner at a side's far end leaves of the run swept straight on past it, on that
/// corner's outside.
#[derive(Clone, Copy)]
pub(super) struct Tip {
    /// Whether that is on the inside of the corner read.
    inside: bool,
    /// How far on it goes for each unit out from the path.
    slope: f64,
}

impl Tip {
    /// For a side that comes to the far corner along `way`, `inward` to the inside of the corner
    /// read, and goes on there along `next`.
    pub(super) fn new(way: Vec2, inward: Vec2, next: Vec2) -> Self {
        Self {
            inside: next.dot(inward) < 0.0,
            slope: way.cross(next).abs() / (1.0 + way.dot(next)).max(0.0),
        }
    }
}

/// How a corner is read: picked by its profile.
enum Reading<'a> {
    ByLevel(ByLevel<'a>),
    InPlane(InPlane<'a>),
}

/// Whether the flat cuts at `corners` leave a sweep of the volume `whole`, but for what the
/// corners take, right within [`FLAT_CUTS`] of it. `pay` is asked for the work before it is
/// done.
pub(super) fn told(
    corners: &[Asked],
    whole: f64,
    zone: f64,
    stop: &Stop,
    pay: &mut dyn FnMut(u64) -> Result<(), MakeError>,
) -> Result<Told, MakeError> {
    let first = read(corners, &[], whole, zone, stop, pay)?;
    if first == Told::Right {
        return Ok(first);
    }
    // by corner, for a profile read by levels whose rows are each one stretch that holds the
    // path, the height of those not known to be
    let mut rows = Vec::with_capacity(corners.len());
    for asked in corners {
        let edges = u64::try_from(asked.outline.pieces).unwrap_or(u64::MAX);
        pay(edges.saturating_mul(3))?;
        // (of a side that leaves the plane the cells hold only what is before that)
        rows.push(if asked.outline.fills() || !asked.corner.in_plane() {
            None
        } else {
            asked.outline.rows(stop)?
        });
    }
    if rows.iter().all(Option::is_none) {
        return Ok(first);
    }
    // (what is refused is named as before)
    Ok(match read(corners, &rows, whole, zone, stop, pay)? {
        Told::Right => Told::Right,
        _ => first,
    })
}

/// [`told`], the corners `rows` gives a height for read by rows.
fn read(
    corners: &[Asked],
    rows: &[Option<Rows>],
    whole: f64,
    zone: f64,
    stop: &Stop,
    pay: &mut dyn FnMut(u64) -> Result<(), MakeError>,
) -> Result<Told, MakeError> {
    let work = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    let mut readings = Vec::with_capacity(corners.len());
    let mut parts = BinaryHeap::new();
    // the loss at each corner and at all, and what is left of the volume where they all are cut
    let mut lost: Vec<Between> = vec![Between::ZERO; corners.len()];
    let mut all = Between::ZERO;
    let mut left = whole;
    // by corner, what halving a part of it takes
    let mut price = Vec::with_capacity(corners.len());
    for (of, asked) in corners.iter().enumerate() {
        let steps = asked.steps();
        pay(work(steps.saturating_mul(2)))?;
        let pieces = asked.outline.pieces;
        let [outer, _] = asked.outline.reach;
        // (the bands and what holds a point of them ask nothing of the least level but that it is
        // the profile's, so one that starts a little inside is read here as well)
        let by_rows = rows.get(of).and_then(Option::as_ref);
        let first = if by_rows.is_some() || (asked.outline.fills() && outer <= zone) {
            let Some(r) = InPlane::new(asked, zone, by_rows, stop) else {
                return Ok(Told::Lost(asked.name));
            };
            // by rows a cell asks each of what holds it by the levels from every piece of the
            // other side, twice, and of the profile's areas twice for each
            let steps = if let Some(by_rows) = by_rows {
                let there = asked.corner.sides.iter().map(Vec::len).sum::<usize>() + 1;
                let areas = pieces.saturating_mul(4);
                steps
                    .saturating_mul(by_rows.gaps.len() + 1)
                    .saturating_add(areas)
                    .saturating_mul(there.saturating_mul(2))
            } else {
                steps
            };
            let cells = r.cells();
            pay(work(cells.len().saturating_mul(steps)))?;
            let mut first = Vec::with_capacity(cells.len() + 1);
            first.push(Part {
                of,
                what: What::Bound,
                loss: Between::about(0.0, r.missed),
            });
            for c in cells {
                let (loss, gone) = r.read(&c)?;
                left -= gone;
                first.push(Part {
                    of,
                    what: What::Cell(c),
                    loss,
                });
            }
            readings.push(Reading::InPlane(r));
            price.push(work(steps));
            first
        } else {
            let Some(r) = ByLevel::new(asked, zone, stop)? else {
                return Ok(Told::Lost(asked.name));
            };
            // the slabs, and the first five parts
            pay(work(pieces).saturating_mul(u64::from(COARSE) + 5))?;
            left -= r.taken(zone)?;
            let Some(first) = r.parts(of, zone)? else {
                return Ok(Told::Lost(asked.name));
            };
            readings.push(Reading::ByLevel(r));
            price.push(work(pieces.saturating_mul(2)));
            first
        };
        for p in first {
            if let Some(l) = lost.get_mut(of) {
                *l = l.plus(p.loss);
            }
            all = all.plus(p.loss);
            if p.loss.doubt() > 0.0 && !matches!(p.what, What::Bound) {
                parts.push(p);
            }
        }
    }
    let worst = |lost: &[Between]| {
        corners
            .iter()
            .zip(lost)
            .max_by(|a, b| a.1.most.total_cmp(&b.1.most))
            .map_or(Told::Right, |(c, _)| Told::Lost(c.name))
    };
    for _ in 0..STEPS.saturating_mul(corners.len()) {
        // (a sum that is no number is no yes)
        if all.most <= FLAT_CUTS * (left - SUMS * whole) - SUMS * SUMS * whole {
            return Ok(Told::Right);
        }
        if all.least > FLAT_CUTS * whole {
            break;
        }
        let Some(part) = parts.pop() else { break };
        let (Some(reading), Some(asked), Some(price)) = (
            readings.get(part.of),
            corners.get(part.of),
            price.get(part.of),
        ) else {
            break;
        };
        pay(*price)?;
        let halves = match (reading, &part.what) {
            (Reading::InPlane(r), What::Cell(c)) => {
                let Some(step) = r.step(c) else { break };
                left += r.read(c)?.1;
                let [a, b] = c.halves(step);
                let mut half = |c: Cell| {
                    let (loss, gone) = r.read(&c)?;
                    left -= gone;
                    Ok::<_, Stopped>((What::Cell(c), loss))
                };
                [half(a)?, half(b)?]
            }
            (Reading::ByLevel(r), &What::Slab([from, to], [p, q])) => {
                let mid = 0.5 * (from + to);
                // a foot not known between two that are: the corner is not told
                let Some(m) = r.feet(mid) else {
                    return Ok(Told::Lost(asked.name));
                };
                let half = |l, f| Ok::<_, Stopped>((What::Slab(l, f), r.slab(l, &f)?));
                [half([from, mid], [p, m])?, half([mid, to], [m, q])?]
            }
            (Reading::ByLevel(r), &What::Back(side, [from, to])) => {
                let mid = 0.5 * (from + to);
                let half = |l| Ok::<_, Stopped>((What::Back(side, l), r.taken_back(side, l)?));
                [half([from, mid])?, half([mid, to])?]
            }
            _ => break,
        };
        let Some(l) = lost.get_mut(part.of) else {
            break;
        };
        // the part's own share out of the sums, its halves' in, rounded outward as the rest
        for sum in [&mut *l, &mut all] {
            sum.least = (sum.least - part.loss.least).next_down();
            sum.most = (sum.most - part.loss.most).next_up();
        }
        for (what, loss) in halves {
            *l = l.plus(loss);
            all = all.plus(loss);
            if loss.doubt() > 0.0 {
                parts.push(Part {
                    of: part.of,
                    what,
                    loss,
                });
            }
        }
    }
    pay(work(corners.len()))?;
    Ok(worst(&lost))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use core::f64::consts::{FRAC_PI_2, PI};

    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::Sense;
    use scx_num::units::Resolution;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, UnitVec3, Vec3};
    use scx_planar::{Region, Segment};

    use super::super::cornered::{Curved, curved, cut_flat_wrong};
    use super::super::walls::crossing::Asks;
    use super::{FILLS, InPlane, Lies, Outline, POLL, Taken, Told, told as judge};
    use crate::error::{MakeError, Unsupported};
    use crate::frames::{Path, Piece};

    /// Pieces laid one after another from the origin along `+x` in the plane: a length, a bend
    /// to the left, and the corner turned to the left after it.
    fn path(go: &[(f64, f64, f64)]) -> Path {
        let (mut at, mut way) = (Point3::ORIGIN, 0.0);
        let mut pieces = Vec::new();
        for &(length, bend, corner) in go {
            let (sin, cos) = fmath::sin_cos(way);
            let (t, n) = (Vec3::new(cos, sin, 0.0), Vec3::new(-sin, cos, 0.0));
            if bend == 0.0 {
                let to = at + t * length;
                pieces.push(Piece::Line { from: at, to });
                at = to;
            } else {
                let centre = at + n * (1.0 / bend);
                let (axis, angle) = if bend > 0.0 {
                    (UnitVec3::Z, length * bend)
                } else {
                    (-UnitVec3::Z, -length * bend)
                };
                pieces.push(Piece::Arc {
                    centre,
                    axis,
                    start: at,
                    angle,
                });
                way += length * bend;
                let (sin, cos) = fmath::sin_cos(way);
                at = centre + Vec3::new(sin, -cos, 0.0) * (1.0 / bend);
            }
            way += corner;
        }
        Path::new(&pieces, Resolution::DEFAULT).unwrap()
    }

    fn ring(points: &[[f64; 2]]) -> Vec<Segment> {
        (0..points.len())
            .map(|i| {
                let ([a, b], [c, d]) = (points[i], points[(i + 1) % points.len()]);
                Segment::line(Point2::new(a, b), Point2::new(c, d))
            })
            .collect()
    }

    fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
        Region::new(outer, holes, Resolution::DEFAULT).unwrap()
    }

    fn bar(a: f64, b: f64, h: f64) -> Region {
        region(ring(&[[a, 0.0], [b, 0.0], [b, h], [a, h]]), vec![])
    }

    /// The profile's `x` to the left of the path, its `y` up; the answer and the work.
    fn ask(path: &Path, region: &Region, most: u64, stop: &Stop) -> (Result<Told, MakeError>, u64) {
        let mut budget = Budget::new(most);
        let axes = (Vec3::Y, Vec3::Z);
        let mut asks = Asks::new(&mut budget);
        let res = Resolution::DEFAULT;
        let told = cut_flat_wrong(path, region, axes, (&[], &[]), res, &mut asks, stop);
        (told, budget.used())
    }

    /// [`ask`] of a path that starts along `-x`, `x` of the profile to its left.
    fn ask_in(path: &Path, region: &Region, left: Vec3) -> (Result<Told, MakeError>, u64) {
        let mut budget = Budget::new(u64::MAX);
        let mut asks = Asks::new(&mut budget);
        let (axes, stop) = ((left, Vec3::Z), Stop::new());
        let res = Resolution::DEFAULT;
        let told = cut_flat_wrong(path, region, axes, (&[], &[]), res, &mut asks, &stop);
        (told, budget.used())
    }

    fn told(path: &Path, region: &Region) -> Told {
        ask(path, region, u64::MAX, &Stop::new()).0.unwrap()
    }

    /// A line of 2000 up to a corner of a right angle, then a quarter of a circle of radius 2 on
    /// the left; and the same path the other way.
    fn line_and_quarter() -> [Path; 2] {
        let arc = (PI, 0.5, 0.0);
        [
            path(&[(2000.0, 0.0, FRAC_PI_2), arc]),
            path(&[(PI, 0.5, FRAC_PI_2), (2000.0, 0.0, 0.0)]),
        ]
    }

    /// Of a flat profile with a tongue 0.001 wide and 1 high, the tongue loses 7.3e-5 of 2.1
    /// where the plane cuts it, by a hand's integral either side of its foot. 128 places over the
    /// profile's reach all miss it and make 6.1e-7 of the loss, which would be allowed.
    #[test]
    fn a_narrow_tongue_loses_what_it_reaches_in() {
        let tongue = [
            [0.0, 0.0],
            [0.5, 0.0],
            [0.5, 1.0],
            [0.499, 1.0],
            [0.499, 1e-4],
            [0.0, 1e-4],
        ];
        for path in line_and_quarter() {
            assert_eq!(told(&path, &region(ring(&tongue), vec![])), Told::Lost(0));
        }
    }

    fn taken(points: &[[f64; 2]], stray: f64) -> Taken {
        let points = points.iter().map(|&[x, y]| Vec2::new(x, y)).collect();
        Taken::Outline { points, stray }
    }

    /// A disc of radius 0.01 whose middle is 0.00988 inside a side of the outline crosses it, wherever the
    /// outline is: 1e13 from the origin too, where the nearest point itself is known to 0.002.
    #[test]
    fn a_disc_across_a_side_is_unsure_far_from_the_origin() {
        for far in [0.0, 1e13] {
            let four = [[0.0, 0.0], [1.0, 3.0], [-2.0, 4.0], [-3.0, 1.0]];
            let cut = taken(&four.map(|q| q.map(|x| x + far)), 1e-4);
            let p = Vec2::new(0.5 + far, 1.53125 + far);
            assert!(cut.lies(p, 0.01) == Lies::Unsure, "{far:e}");
            assert!(cut.lies(p, 0.009) == Lies::In, "{far:e}");
        }
    }

    /// Of a side whose length squared is past the largest double nothing is known.
    #[test]
    fn a_disc_beside_a_side_past_all_squares_is_unsure() {
        let most = 1e308;
        let cut = taken(
            &[[-2.0, -1.0], [most, -1.0], [most, most], [-2.0, most]],
            0.0,
        );
        for e in [0.5, 3.0] {
            assert!(cut.lies(Vec2::ZERO, e) == Lies::Unsure, "{e}");
        }
    }

    /// A corner beside an arc of radius 1e-4, under a profile that reaches `inner` to the inside:
    /// the path, and the same the other way.
    fn small(inner: f64) -> ([Path; 2], Region) {
        let (r, l) = (1e-4, 3e-4);
        let arc = PI * r / 3.0;
        let paths = [
            path(&[(l, 0.0, FRAC_PI_2), (arc, 1.0 / r, 0.0)]),
            path(&[(arc, 1.0 / r, FRAC_PI_2), (l, 0.0, 0.0)]),
        ];
        let four = [[-2e-5, 0.0], [inner, 0.0], [inner, 1e-4], [-2e-5, 9e-5]];
        (paths, region(ring(&four), vec![]))
    }

    /// A profile that reaches in by less than the resolution loses what a larger one does: of
    /// `x` from -9e-6 to 9e-6, 1.0968e-17 of 6.9179e-13, 1.6e-5 of the whole.
    #[test]
    fn a_reach_under_the_resolution_counts() {
        let d = 9e-6;
        let four = [[-d, 0.0], [d, 0.0], [d, 1e-4], [-d, 9e-5]];
        let thin = region(ring(&four), vec![]);
        for p in small(d).0 {
            assert_eq!(told(&p, &thin), Told::Lost(0));
        }
        // above it, and where so little is lost that it is right
        for (inner, want) in [
            (3e-5, Told::Lost(0)),
            (9e-6, Told::Lost(0)),
            (1e-6, Told::Right),
        ] {
            let (paths, region) = small(inner);
            for p in paths {
                assert_eq!(told(&p, &region), want, "{inner}");
            }
        }
    }

    /// A line of 10, a corner of 150 degrees, a line of 3e-5 and an arc that leaves the plane: the
    /// curve the runs meet on is followed 8.04e-6 in, as far as the short line's end.
    fn not_followed() -> Path {
        let (sin, cos) = fmath::sin_cos(5.0 * PI / 6.0);
        let way = Vec3::new(cos, sin, 0.0);
        let on = Point3::ORIGIN + way * 3e-5;
        let axis = Vec3::new(sin, -cos, 0.0).normalized().unwrap();
        let pieces = [
            Piece::Line {
                from: Point3::new(-10.0, 0.0, 0.0),
                to: Point3::ORIGIN,
            },
            Piece::Line {
                from: Point3::ORIGIN,
                to: on,
            },
            Piece::Arc {
                centre: on + Vec3::Z * 30.0,
                axis,
                start: on,
                angle: 0.7,
            },
        ];
        Path::new(&pieces, Resolution::DEFAULT).unwrap()
    }

    /// A profile that is no box, from `outer` to `inner` inside the path.
    fn slanted(outer: f64, inner: f64) -> Region {
        region(
            ring(&[[outer, 0.0], [inner, 0.0], [inner, 1.0], [0.9 * outer, 1.0]]),
            vec![],
        )
    }

    /// Where the curve is not followed all the runs have at the levels inside is counted, 8.5e-5
    /// here, and over the resolution the corner is not told.
    #[test]
    fn a_curve_not_followed_is_no_yes() {
        for (outer, inner, want) in [
            (-1.0, 1e-6, Told::Right),
            (-1.0, 8.5e-6, Told::Lost(0)),
            (-20.0, 8.5e-6, Told::Right),
            (-20.0, 3e-5, Told::Lost(0)),
        ] {
            let got = told(&not_followed(), &slanted(outer, inner));
            assert_eq!(got, want, "{outer} {inner}");
        }
    }

    /// A box is told right in the plane only where what the cut takes lies there: here it reaches
    /// 7.5 along the side out, which leaves the plane 1 past the corner.
    #[test]
    fn a_box_cut_past_where_a_side_leaves_the_plane_is_no_yes() {
        let (sin, cos) = fmath::sin_cos(5.0 * PI / 6.0);
        let way = Vec3::new(cos, sin, 0.0);
        let on = Point3::ORIGIN + way;
        let axis = Vec3::new(sin, -cos, 0.0).normalized().unwrap();
        let pieces = [
            Piece::Line {
                from: Point3::new(-10.0, 0.0, 0.0),
                to: Point3::ORIGIN,
            },
            Piece::Line {
                from: Point3::ORIGIN,
                to: on,
            },
            Piece::Arc {
                centre: on + Vec3::Z * 30.0,
                axis,
                start: on,
                angle: 0.7,
            },
        ];
        let p = Path::new(&pieces, Resolution::DEFAULT).unwrap();
        for region in [bar(-1.0, 2.0, 1.0), slanted(-1.0, 2.0)] {
            assert_eq!(told(&p, &region), Told::Lost(0));
        }
    }

    /// The corners read of `path`.
    fn read(path: &Path, region: &Region) -> Curved {
        let mut budget = Budget::new(u64::MAX);
        let mut asks = Asks::new(&mut budget);
        let (axes, res) = ((Vec3::Y, Vec3::Z), Resolution::DEFAULT);
        curved(path, region, axes, (&[], &[]), res, &mut asks, &Stop::new())
            .unwrap()
            .unwrap()
    }

    /// What a profile leaves out of the box it is read as is counted, all along the runs.
    #[test]
    fn what_a_box_leaves_out_is_counted() {
        let c = 3e-5;
        let cut = ring(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0 - c],
            [1.0 - c, 1.0],
            [0.0, 1.0],
        ]);
        let cut = region(cut, vec![]);
        let q = read(&line_and_quarter()[0], &cut);
        let asked = &q.asked[0];
        assert!(asked.outline.fills());
        let missing = asked.outline.missing;
        assert!(missing >= 0.5 * c * c && missing < 0.5 * c * c + 1e-11);
        // the line of 2000 and the arc, of 3.1 on its line and less inside
        let missed = InPlane::new(asked, 1e-5, None, &Stop::new())
            .unwrap()
            .missed;
        assert!(missed >= 2003.0 * missing, "{missed}");
        // more than that is no box
        let c = (4.0 * FILLS).sqrt();
        let cut = ring(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0 - c],
            [1.0 - c, 1.0],
            [0.0, 1.0],
        ]);
        let q = read(&line_and_quarter()[0], &region(cut, vec![]));
        assert!(!q.asked[0].outline.fills());
    }

    /// A disc drawn with `n` lines.
    fn gon(n: u32, r: f64) -> Region {
        let points: Vec<[f64; 2]> = (0..n)
            .map(|i| {
                let (sin, cos) = fmath::sin_cos(2.0 * PI * f64::from(i) / f64::from(n));
                [r * cos, r * sin]
            })
            .collect();
        region(ring(&points), vec![])
    }

    /// A stop that comes while a profile of many pieces is read ends that reading, before more
    /// work is asked for; also where the reading would have found nothing.
    #[test]
    fn a_stop_in_the_middle_of_a_reading_ends_it() {
        let many = gon(3 * u32::try_from(POLL).unwrap(), 0.5);
        let q = read(&line_and_quarter()[0], &many);
        // set as the work of the `at`th step is granted
        let late = |q: &Curved, at: usize| {
            let (stop, mut asked) = (Stop::new(), 0);
            let told = judge(&q.asked, q.whole, 1e-5, &stop, &mut |_| {
                stop.check()?;
                asked += 1;
                if asked == at {
                    stop.set();
                }
                Ok(())
            });
            (told, asked)
        };
        for at in 1..=6 {
            let (told, asked) = late(&q, at);
            assert!(matches!(told, Err(MakeError::Stopped(_))), "{at}: {told:?}");
            assert_eq!(asked, at);
        }
        let none = read(&not_followed(), &slanted(-1.0, 3e-5));
        assert!(matches!(late(&none, 1).0, Err(MakeError::Stopped(_))));

        let set = Stop::new();
        set.set();
        let outline = &q.asked[0].outline;
        assert!(outline.between([0.0, 0.1], &set).is_err());
        let level = (Vec2::new(1.0, 0.0), 0.0);
        let up = Vec2::new(0.0, 1.0);
        let bent = region(
            vec![
                Segment::bezier(&[
                    Point2::new(0.0, 0.0),
                    Point2::new(0.2, -0.5),
                    Point2::new(0.5, -0.6),
                    Point2::new(0.8, -0.5),
                    Point2::new(1.0, 0.0),
                ])
                .unwrap(),
                Segment::line(Point2::new(1.0, 0.0), Point2::new(0.0, 0.0)),
            ],
            vec![],
        );
        for r in [&many, &bent] {
            assert!(Outline::new(r, level, up, [0.0, 1.0], 1.0, &set).is_err());
        }
    }

    /// Of many corners alike, each to be halved many times, a halving is paid for the same however
    /// many there are.
    #[test]
    fn a_halving_is_paid_for_alike_however_many_corners_there_are() {
        let used = |n: usize| {
            let p = path(&vec![(4.0, 0.1, 0.3); n]);
            let (told, used) = ask(&p, &gon(12, 0.5), u64::MAX, &Stop::new());
            assert_eq!(told.unwrap(), Told::Right);
            used
        };
        let (few, many) = (used(100), used(400));
        // (every corner needs some halvings, of twelve pieces twice)
        assert!(few > 100 * 12 * (46 + 30 + 37 + 48), "{few}");
        assert!(many < 5 * few, "{many} of {few}");
    }

    /// The area between two levels of a disc, a disc with a hole and a polygon, the levels
    /// between its vertices, against circular segments and trapezia.
    #[test]
    fn the_area_between_two_levels_is_held() {
        let segment = |r: f64, d: f64| {
            let d = d.clamp(-r, r);
            r * r * fmath::acos(-d / r) + d * ((r - d) * (r + d)).sqrt()
        };
        let q = Point2::new;
        let disc = |r: f64, sense: Sense| {
            let (a, b) = (q(0.0, -r), q(0.0, r));
            vec![
                Segment::arc(q(0.0, 0.0), a, b, sense),
                Segment::arc(q(0.0, 0.0), b, a, sense),
            ]
        };
        // the greatest and the least level lie past the vertices, on the arcs
        let ringed = region(
            disc(2.0, Sense::Forward),
            vec![vec![Segment::circle(q(0.0, 0.0), 1.5, Sense::Forward)]],
        );
        let seen = |r: &Region, reach: [f64; 2], height: f64| {
            let level = (Vec2::new(1.0, 0.0), 0.0);
            Outline::new(r, level, Vec2::new(0.0, 1.0), reach, height, &Stop::new()).unwrap()
        };
        let o = seen(&ringed, [-2.0, 2.0], 4.0);
        assert!(!o.fills());
        for [a, b] in [
            [-2.0, 2.0],
            [1.9, 2.0],
            [1.4999, 1.5001],
            [-1.7, 0.3],
            [0.0, 1e-3],
        ] {
            let want = segment(2.0, b) - segment(2.0, a) - segment(1.5, b) + segment(1.5, a);
            let got = o.between([a, b], &Stop::new()).unwrap();
            assert!(
                got.least <= want + 1e-14 && got.most >= want - 1e-14,
                "{got:?} {want}"
            );
            assert!(got.doubt() < 1e-10, "{got:?}");
        }
        let leaning = region(
            ring(&[[0.0, 0.0], [2.0, 0.0], [3.0, 1.0], [1.0, 1.0]]),
            vec![],
        );
        let o = seen(&leaning, [0.0, 3.0], 1.0);
        assert!(!o.fills());
        let got = o.between([0.25, 0.75], &Stop::new()).unwrap();
        assert!(
            (got.most - 0.25).abs() < 1e-10 && got.least <= 0.25,
            "{got:?}"
        );
    }

    /// What is cut from one run and lies in the other counts for a profile that fills its box
    /// alone. A leaning one is as wide at every level, but its widths do not lie over each other,
    /// and one with an ellipse in its outline is read as wide as it may be.
    #[test]
    fn only_a_full_box_is_given_what_the_other_run_holds() {
        let p = path(&[(15.0, 0.0, FRAC_PI_2), (0.5, 0.0, 0.0), (9.6, 0.125, 0.0)]);
        assert_eq!(told(&p, &bar(0.0, 2.0, 1.5)), Told::Right);
        let leaning = ring(&[[0.0, 0.0], [1.0, 0.0], [2.0, 1.5], [1.0, 1.5]]);
        assert_eq!(told(&p, &region(leaning, vec![])), Told::Lost(0));
        let curved = vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(2.0, 0.0)),
            Segment::bezier(&[
                Point2::new(2.0, 0.0),
                Point2::new(2.2, 0.5),
                Point2::new(2.5, 1.0),
                Point2::new(1.0, 1.5),
                Point2::new(0.0, 1.5),
            ])
            .unwrap(),
            Segment::line(Point2::new(0.0, 1.5), Point2::new(0.0, 0.0)),
        ];
        assert_eq!(told(&p, &region(curved, vec![])), Told::Lost(0));
        // the same short side under a bar with a slot
        let slot = ring(&[[0.5, 0.5], [0.5, 1.0], [1.5, 1.0], [1.5, 0.5]]);
        let outer = ring(&[[0.0, 0.0], [2.0, 0.0], [2.0, 1.5], [0.0, 1.5]]);
        assert_eq!(told(&p, &region(outer, vec![slot])), Told::Lost(0));
    }

    /// The profile leaning 1 over a height of 1.5, from 2 outside the path to 2 inside it.
    fn shear() -> Region {
        region(
            ring(&[[-2.0, 0.0], [1.0, 0.0], [2.0, 1.5], [-1.0, 1.5]]),
            vec![],
        )
    }

    /// Two arcs at 120 degrees, the second bending away.
    fn bent_away() -> Path {
        path(&[
            (3.6, 1.0 / 3.0, 120.0_f64.to_radians()),
            (5.1, -1.0 / 5.1, 0.0),
        ])
    }

    /// The rows of a profile are told to be one stretch each that holds the path only where they
    /// are, and how many reach a level is held between two numbers.
    #[test]
    fn rows_are_told_where_each_is_one_stretch_that_holds_the_path() {
        let stop = Stop::new();
        let seen = |r: &Region| read(&bent_away(), r).asked[0].outline.clone();
        let disc = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
        for r in [shear(), region(vec![disc], vec![]), bar(-1.0, 2.0, 1.5)] {
            let rows = seen(&r).rows(&stop).unwrap().unwrap();
            assert!(rows.loose < 1e-11 && rows.gaps.is_empty());
        }
        // rows that miss the path, and rows in two parts by a notch
        let off = ring(&[[-1.0, 0.0], [1.0, 0.0], [2.0, 1.5], [0.1, 1.5]]);
        let notch = [
            [-1.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.5],
            [1.0, 0.5],
            [0.5, 1.5],
            [-1.0, 1.5],
        ];
        let hole = ring(&[[0.5, 0.5], [0.5, 1.0], [1.5, 1.0], [1.5, 0.5]]);
        let outer = ring(&[[-1.0, 0.0], [2.0, 0.0], [2.0, 1.5], [-1.0, 1.5]]);
        for r in [region(off, vec![]), region(ring(&notch), vec![])] {
            assert!(seen(&r).rows(&stop).unwrap().is_none());
        }
        // a hole leaves a gap in them
        let rows = seen(&region(outer, vec![hole])).rows(&stop).unwrap();
        let gaps = rows.unwrap().gaps;
        assert!(gaps.len() == 1, "{gaps:?}");
        assert!((gaps[0][0] - 0.5).abs() < 1e-11 && (gaps[0][1] - 1.5).abs() < 1e-11);
        let o = seen(&shear());
        for (level, want) in [
            (0.0, 1.5),
            (0.5, 1.5),
            (1.5, 0.75),
            (-1.5, 0.75),
            (-0.5, 1.5),
        ] {
            let got = o.reaching(level, &stop).unwrap();
            let held = got.least <= want + 1e-12 && want <= got.most + 1e-12;
            assert!(held && got.most - got.least < 2e-4, "{level}: {got:?}");
        }
    }

    /// A leaning profile is given what the other run holds, row by row: main's cut is right there,
    /// though what it takes at each level is not what the curve takes. So is a round profile past
    /// a short side.
    #[test]
    fn a_leaning_profile_is_given_what_the_other_run_holds_in_its_rows() {
        assert_eq!(told(&bent_away(), &shear()), Told::Right);
        let short = path(&[
            (15.0, 0.0, FRAC_PI_2),
            (0.5, 0.0, 0.0),
            (3.6, 1.0 / 3.0, 0.0),
        ]);
        let disc = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
        for profile in [shear(), region(vec![disc], vec![])] {
            assert_eq!(told(&short, &profile), Told::Right);
        }
    }

    /// A holed profile past a short side is right where the hole is clear of what the plane and
    /// the curve part by, and no yes where it is not.
    #[test]
    fn a_holed_profile_is_given_nothing_at_the_holes_levels() {
        let short = path(&[
            (15.0, 0.0, FRAC_PI_2),
            (0.5, 0.0, 0.0),
            (3.6, 1.0 / 3.0, 0.0),
        ]);
        let holed = |from: f64, to: f64| {
            let outer = ring(&[[-1.0, 0.0], [2.0, 0.0], [2.0, 1.5], [-1.0, 1.5]]);
            let hole = ring(&[[from, 0.1], [from, 1.4], [to, 1.4], [to, 0.1]]);
            region(outer, vec![hole])
        };
        assert_eq!(told(&short, &holed(1.9, 1.9003)), Told::Right);
        assert_eq!(told(&short, &holed(0.8, 1.8)), Told::Lost(0));
    }

    /// A bar as wide as the straight piece out of the corner is long: what the plane takes of the
    /// run in ends right at that piece's end, and is held by it.
    #[test]
    fn a_cut_that_ends_with_the_next_piece_is_held_by_it() {
        let p = path(&[
            (15.0, 0.0, FRAC_PI_2),
            (3.0, 0.0, 0.0),
            (1.2 * 2.1, 1.0 / 2.1, 0.0),
        ]);
        assert_eq!(told(&p, &bar(0.0, 3.0, 1.5)), Told::Right);
    }

    /// It is given nothing for a body that is wrong: the two runs united whole, one of them out
    /// on the far side of the other (3.5e-4 too large); the second run cut past the first one's
    /// free end, where nothing else is; and a profile not wide enough outside the path to hold
    /// what comes out there.
    #[test]
    fn a_leaning_profile_is_given_nothing_for_a_wrong_body() {
        let judged = |cuts: &dyn Fn(&mut super::Asked)| {
            let mut q = read(&bent_away(), &shear());
            cuts(&mut q.asked[0]);
            judge(&q.asked, q.whole, 1e-5, &Stop::new(), &mut |_| Ok(())).unwrap()
        };
        assert_eq!(judged(&|_| ()), Told::Right);
        // a box that takes nothing
        let none = [(Vec2::new(1.0, 0.0), -1e9); 4];
        assert_eq!(judged(&|a| a.cuts = [none; 2]), Told::Lost(0));
        let past = |a: &mut super::Asked| {
            let s = a.corner.sides[0][0];
            let (on, n) = (s.ways[1], s.normals()[1]);
            a.cuts[1] = [
                (on, on.dot(s.to) + 1.0),
                (-on, -on.dot(s.to)),
                (n, n.dot(s.to) + 2.0),
                (-n, -n.dot(s.to) - 0.2),
            ];
        };
        assert_eq!(judged(&past), Told::Lost(0));
        let narrow = ring(&[[0.0, 0.0], [1.0, 0.0], [2.0, 1.5], [0.0, 1.5]]);
        assert_eq!(told(&bent_away(), &region(narrow, vec![])), Told::Lost(0));
    }

    /// The line of length 1 between two corners is swept on past the second by up to 2, and the
    /// plane at the first takes some of that behind the arc's free end, where nothing else is:
    /// 0.0403 of 83.1943. Where the line is long enough its plane does not come there.
    #[test]
    fn what_the_plane_takes_past_the_next_corner_is_lost() {
        let (quarter, first) = (FRAC_PI_2, (1.2 * 2.1, 1.0 / 2.1, FRAC_PI_2));
        let short = path(&[first, (1.0, 0.0, -quarter), (15.0, 0.0, 0.0)]);
        assert_eq!(told(&short, &shear()), Told::Lost(0));
        let two_arcs = path(&[(3.6, 1.0 / 3.0, quarter), (5.1, 1.0 / 5.1, 0.0)]);
        assert_eq!(told(&two_arcs, &shear()), Told::Right);
    }

    /// At 120 and 150 degrees between an arc and one that bends away, the first run comes back
    /// past the plane and out on the far side of the other: a body 1.1e-3 and 1.1e-2 too large.
    #[test]
    fn an_uncut_piece_on_the_far_side_of_the_other_run_is_no_part_of_the_sweep() {
        for (r, corner) in [(3.0, 120.0f64), (8.0, 150.0f64)] {
            let first = (1.2 * r, 1.0 / r, corner.to_radians());
            let p = path(&[first, (1.7 * r, -1.0 / (1.7 * r), 0.0)]);
            assert_eq!(told(&p, &bar(0.0, 2.0, 1.5)), Told::Lost(0), "{r}");
        }
    }

    /// A step aside of an arc: the corner past the short piece is cut right as well, what is cut
    /// there lying in the arc's run on past the first.
    #[test]
    fn a_short_step_between_two_corners_is_right_outside_the_first() {
        for short in [0.5, 1.0, 3.0] {
            let p = path(&[
                (9.6, 0.125, FRAC_PI_2),
                (short, 0.0, -FRAC_PI_2),
                (15.0, 0.0, 0.0),
            ]);
            assert_eq!(told(&p, &bar(-3.0, 0.0, 1.5)), Told::Right, "{short}");
        }
    }

    /// Two arcs that mirror each other in the plane lose nothing, under any profile.
    #[test]
    fn mirrored_arcs_are_right_under_any_profile() {
        let p = path(&[(36.0, 1.0 / 33.0, FRAC_PI_2), (36.0, 1.0 / 33.0, 0.0)]);
        let disc = vec![Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward)];
        let bore = vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)];
        assert_eq!(told(&p, &region(disc, vec![bore])), Told::Right);
        assert_eq!(told(&p, &bar(-4.0, 6.0, 3.0)), Told::Right);
        assert_eq!(told(&p, &bar(2.0, 6.0, 3.0)), Told::Right);
    }

    /// An arc that leaves the corner's plane is not read, which is not the answer "right".
    #[test]
    fn a_corner_beside_a_tilted_arc_is_not_read() {
        let (from, at) = (Point3::ORIGIN, Point3::new(24.0, 0.0, 0.0));
        let pieces = [
            Piece::Line { from, to: at },
            Piece::Arc {
                centre: at + Vec3::Z * 30.0,
                axis: UnitVec3::X,
                start: at,
                angle: 0.7,
            },
        ];
        let p = Path::new(&pieces, Resolution::DEFAULT).unwrap();
        assert_eq!(told(&p, &bar(-2.0, 2.0, 1.0)), Told::Unread(vec![0]));
        // nor does it hide another corner of the path that is off
        let back = Point3::new(0.0, -2.0, 0.0);
        let turn = Piece::Arc {
            centre: back,
            axis: -UnitVec3::Z,
            start: Point3::new(-2.0, -2.0, 0.0),
            angle: FRAC_PI_2,
        };
        // (it ends at the origin going +x; before it a line up to a corner of a right angle)
        let up = Piece::Line {
            from: Point3::new(18.0, -2.0, 0.0),
            to: Point3::new(-2.0, -2.0, 0.0),
        };
        let p = Path::new(&[up, turn, pieces[0], pieces[1]], Resolution::DEFAULT).unwrap();
        let (told, _) = ask_in(&p, &bar(-0.5, 0.5, 1.0), -Vec3::Y);
        assert_eq!(told.unwrap(), Told::Lost(0));
    }

    /// The reading is paid for and stopped, also where it finds nothing to read.
    #[test]
    fn the_reading_is_paid_for_and_stops() {
        let set = Stop::new();
        set.set();
        // no arc: a long zigzag
        let zigzag: Vec<(f64, f64, f64)> = (0..900)
            .map(|i| (5.0, 0.0, if i % 2 == 0 { 0.4 } else { -0.4 }))
            .collect();
        // the one arc past them all, under a profile of many pieces
        let mut late = zigzag.clone();
        late.push((40.0, 0.01, 0.0));
        let many: Vec<[f64; 2]> = (0..200)
            .map(|i| {
                let (sin, cos) = fmath::sin_cos(PI * f64::from(i) / 100.0);
                [cos, sin]
            })
            .collect();
        let many = region(ring(&many), vec![]);
        for (p, r, least) in [
            (path(&zigzag), bar(-1.0, 1.0, 1.0), 900),
            (path(&late), many, 200 * 900),
            (line_and_quarter()[0].clone(), bar(0.0, 0.5, 1.0), 20),
        ] {
            assert!(matches!(
                ask(&p, &r, u64::MAX, &set).0,
                Err(MakeError::Stopped(_))
            ));
            let (_, used) = ask(&p, &r, u64::MAX, &Stop::new());
            assert!(used >= least, "{used} for {least}");
            for most in [0, 1, used / 2, used - 1] {
                let (short, _) = ask(&p, &r, most, &Stop::new());
                assert!(
                    matches!(
                        short,
                        Err(MakeError::Unsupported(Unsupported::CrossingWork(_)))
                    ),
                    "{most} of {used}: {short:?}"
                );
            }
            assert!(ask(&p, &r, used, &Stop::new()).0.is_ok());
        }
    }
}
