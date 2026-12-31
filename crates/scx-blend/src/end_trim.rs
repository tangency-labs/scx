// Written for solidcorex. Apache-2.0.
//! Where a straight blend ends on a curved face that is no cylinder, cone or ball (row `PF12742`,
//! issue 3466): a barrel or an oval post, a wall turned or drawn from a spline.
//!
//! The rail of a straight edge between two planes, blended at one size, is a line in its support's
//! plane beside the edge. The end face carried on past the edge's vertex cuts that plane in curves.
//! The one through the vertex is the end's own trim: the blend ends where it first reaches the
//! rail's line. That is read off the whole trim at the asked size, so it doesn't matter whether a
//! smaller blend would have had the same end: a wall may fold on the way, as long as its trim goes
//! on to the rail without crossing itself or going back over the edge.
//!
//! The curves come from the closed forms or the certified intersector, every one within the box asked,
//! and are read as chords that are proved to stay within half the approximation tolerance of them.
//! Wherever a curve can meet the rail's line, its chords come within twice that tolerance of it. So
//! the other places where the face meets the line are known too, and the end is told from them
//! ([`Trim::End`]). Where the chords come that near and don't go over the line, the curve may meet it
//! or not: a trim that does so before its end isn't read.

use std::borrow::Cow;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Intersection;
use scx_ssi::general::Branch;
use scx_ssi::{Answer, SsiError};
use scx_surface::{Plane, Surface, SurfaceError};

use crate::flat::Halt;

/// The rail's line and the edge's, in the support's plane.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rail {
    /// The edge's end.
    pub(crate) vertex: Point3,
    /// Along the edge into the body, a unit vector.
    pub(crate) inward: Vec3,
    /// Across the support from the edge to the rail, square to `inward`.
    pub(crate) over: Vec3,
    /// How far along the edge to look, either way.
    pub(crate) reach: f64,
}

/// What the end face's trim through the vertex does; places are distances along the edge from the
/// vertex, into the body.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Trim {
    /// It reaches the rail's line first at `near`, on a simple curve between the edge and the rail.
    End {
        near: f64,
        /// The next place on either side, out of the body and into it, where the face meets the
        /// line, however near; infinite where there is none.
        others: [f64; 2],
        /// How well `near` is known: every place where the curve can go over the line there is
        /// within it, and no other place is.
        within: f64,
    },
    /// It is no such end, and the line meets the face `met` times, 2 for any more. `middle` is where the
    /// trim comes nearest the rail.
    Lost {
        met: usize,
        middle: f64,
        /// Whether it ended on the rim of the face carried on, so that a face carried on further may
        /// show more.
        rim: bool,
        /// Whether it turned back over the edge and never reached the rail.
        back: bool,
        /// Whether it reached the rail, but went back over the edge inside the body on its way: the
        /// edge meets the face again there, so what is left of it is in pieces.
        parted: bool,
    },
    /// It is read, and allows more than one answer: parts of it that lead to different ends, or places
    /// that can't be told apart as near as they are known.
    Unsure,
}

/// A traced curve in the plane: along the edge, and across it as a part of the way to the rail.
type Chain = Vec<Point2>;

/// The trim of `face` over `on` through the rail's vertex; `None` where it can't be read.
///
/// perf: one certified plane section of the face.
pub(crate) fn trim(
    (face, on): (&Surface, &Extent2d),
    rail: &Rail,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Trim>, Halt> {
    let width = rail.over.length();
    let Some((frame, floor)) = Frame::new(
        rail.vertex,
        rail.inward.cross(rail.over / width),
        rail.inward,
    )
    .zip(window(rail.reach, width)) else {
        return Ok(None);
    };
    let plane = Surface::Plane(Plane::new(frame));
    let (net, gap) =
        match scx_surface::read_as(face, on, res.zone().mm(), Proofs::Prove, budget, stop) {
            Ok((net, gap)) => (net, Accuracy::new(scx_num::units::Length::from_mm(gap))),
            Err(SurfaceError::Exhausted(x)) => return Err(Halt::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(Halt::Stopped),
            Err(_) => return Ok(None),
        };
    let net: Cow<'_, Surface> = net;
    let acc = [gap.unwrap_or(Accuracy::ZERO), Accuracy::ZERO];
    let within = res.approx();
    let answer = match scx_ssi::intersect(&net, on, &plane, &floor, acc, res, within, budget, stop)
    {
        Ok(t) => t,
        Err(SsiError::Budget(x)) => return Err(Halt::Exhausted(x)),
        Err(SsiError::Stopped) => return Err(Halt::Stopped),
        Err(_) => return Ok(None),
    };
    let curves: Vec<(Curve, Extent1d)> = match answer {
        Answer::Closed(Intersection::Empty) => Vec::new(),
        Answer::Closed(Intersection::Pieces { curves, .. })
            if curves.iter().all(|c| c.near <= within) =>
        {
            curves.into_iter().map(|c| (c.curve, c.span)).collect()
        }
        // what the tracing owes is left aside: which place is the end is all that is read here
        Answer::Traced(t) if t.coincident.is_empty() => {
            let over = |b: Branch| (Curve::Nurbs(b.curve.clone()), b.curve.domain());
            t.branches.into_iter().map(over).collect()
        }
        _ => return Ok(None),
    };
    let flat = |p: Point3| {
        let p = p - rail.vertex;
        Point2::new(p.dot(rail.inward), p.dot(rail.over) / (width * width))
    };
    let tol = within.mm();
    let mut chains: Vec<Chain> = Vec::with_capacity(curves.len());
    for (curve, over) in &curves {
        let Some(points) = chords(curve, *over, 0.5 * tol, budget, stop)? else {
            return Ok(None);
        };
        let mut chain: Chain = points.into_iter().map(flat).collect();
        // a chord of no length has no direction
        chain.dedup();
        if chain.len() > 1 {
            chains.push(chain);
        }
    }
    read(
        &joined(chains, width, tol, budget, stop)?,
        width,
        tol,
        budget,
        stop,
    )
}

/// Work is paid for before it is done, and the stop looked at.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(1 + units as u64).map_err(Halt::Exhausted)
}

/// The points of `curve` over `over` whose chords are proved to stay within `sag` of it: over a
/// stretch of length `h` by at most `h^2 / 8` times the greatest second derivative there. `None` where
/// the halvings run out before that holds.
fn chords(
    curve: &Curve,
    over: Extent1d,
    sag: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point3>>, Halt> {
    /// The halvings of a stretch between two knots at most.
    const HALVES: u32 = 20;
    /// The knots read for one unit of work.
    const BLOCK: usize = 16;
    let mut stops = vec![over.min()];
    if let Curve::Nurbs(n) = curve {
        let knots = n.knot_vector().knots();
        pay(knots.len() / BLOCK, budget, stop)?;
        let inside = |t: &f64| over.min() < *t && *t < over.max();
        stops.extend(knots.iter().copied().filter(inside));
        stops.dedup();
    }
    stops.push(over.max());
    let straight =
        matches!(curve, Curve::Line(_)) || matches!(curve, Curve::Nurbs(n) if n.degree() == 1);
    let mut points = vec![curve.point(over.min())];
    for (&a, &b) in stops.iter().zip(stops.iter().skip(1)) {
        let mut left = vec![(a, b, 0)];
        while let Some((a, b, halved)) = left.pop() {
            pay(1, budget, stop)?;
            if !straight {
                let bend = curve.enclose_jet2_hull_centred(Ivl::new(a, b)).d[1];
                let most = fmath::hypot(fmath::hypot(bend.x.mag(), bend.y.mag()), bend.z.mag());
                let off = (b - a) * (b - a) * most / 8.0;
                // a bound that is no number holds nothing
                if !off.is_finite() || off > sag {
                    let mid = 0.5 * (a + b);
                    if halved == HALVES || mid <= a || b <= mid {
                        return Ok(None);
                    }
                    left.extend([(mid, b, halved + 1), (a, mid, halved + 1)]);
                    continue;
                }
            }
            points.push(curve.point(b));
        }
    }
    Ok(Some(points))
}

/// The chains with those joined that meet end to end: a curve is given in pieces at a seam or a joint
/// of the face. Two are joined only where each has no other end near it but the other's, so no order of
/// the chains tells which two of three it would be. The joint lies half way between the two ends, so
/// neither is the one that counts.
fn joined(
    mut chains: Vec<Chain>,
    width: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Chain>, Halt> {
    let near = |a: Point2, b: Point2| fmath::hypot(a.x - b.x, (a.y - b.y) * width) <= tol;
    let half = |a: Point2, b: Point2| Point2::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
    let ends = |c: &Chain| c.first().copied().zip(c.last().copied());
    loop {
        let all: Vec<(usize, bool, Point2)> = chains
            .iter()
            .enumerate()
            .filter_map(|(i, c)| ends(c).map(|(a, b)| [(i, false, a), (i, true, b)]))
            .flatten()
            .collect();
        // the one other end near `e`
        let mate = |e: &(usize, bool, Point2)| {
            let mut there = (all.iter()).filter(|o| (o.0, o.1) != (e.0, e.1) && near(o.2, e.2));
            there.next().copied().filter(|_| there.next().is_none())
        };
        let mut pair = None;
        for a in &all {
            pay(2 * all.len(), budget, stop)?;
            if let Some(b) = mate(a)
                && a.0 < b.0
                && mate(&b).is_some_and(|m| (m.0, m.1) == (a.0, a.1))
            {
                pair = Some((*a, b));
                break;
            }
        }
        let Some(((i, i_last, p), (j, j_last, q))) = pair else {
            break;
        };
        // `j` is the later of the two
        let mut second = chains.remove(j);
        if j_last {
            second.reverse();
        }
        if let Some(first) = chains.get_mut(i) {
            if !i_last {
                first.reverse();
            }
            first.pop();
            first.push(half(p, q));
            first.extend(second.into_iter().skip(1));
            // the joint may be the next point, or the one before
            first.dedup();
        }
    }
    for chain in &mut chains {
        pay(chain.len(), budget, stop)?;
        if let Some((a, b)) = ends(chain).filter(|&(a, b)| chain.len() > 3 && near(a, b)) {
            if let Some(end) = chain.first_mut() {
                *end = half(a, b);
            }
            chain.pop();
            chain.dedup();
            from_the_lowest(chain);
        }
    }
    chains.retain(|c| c.len() > 1);
    Ok(chains)
}

/// A closed chain, given without its last point, from its lowest point on and to it again. It starts where the tracing did, or where
/// two pieces were joined, and that may be on one of the lines.
fn from_the_lowest(chain: &mut Chain) {
    let low = |a: &Point2, b: &Point2| a.y.total_cmp(&b.y).then(a.x.total_cmp(&b.x));
    let least = (chain.iter().enumerate()).min_by(|(_, a), (_, b)| low(a, b));
    let first = least.map_or(0, |(i, _)| i);
    chain.rotate_left(first);
    chain.extend(chain.first().copied());
}

/// The box in the support's plane: along the edge as far as `reach`, across it from behind the edge
/// to past the rail. The two sides stand at no round part of the width, so that a face as wide as
/// the blend, or twice as wide, doesn't end on one.
fn window(reach: f64, width: f64) -> Option<Extent2d> {
    let along = Extent1d::new(-reach, reach)?;
    let across = Extent1d::new(-0.37 * width, 1.43 * width)?;
    Some(Extent2d::from_intervals(along, across))
}

/// A stretch of a chain that stays so near the rail's line that its curve can meet the line anywhere
/// along it, and can meet it nowhere else near by.
#[derive(Debug, Clone, Copy)]
struct Place {
    chain: usize,
    /// The first and the last piece it is on.
    pieces: [usize; 2],
    /// Its least and greatest place along the edge.
    span: [f64; 2],
    /// Where the chords go over the line, if they come from one side and leave to the other: the curve
    /// then goes over it too.
    over: Option<Over>,
    /// Whether the chain starts or ends on it, on the rim of the face carried on: carried on
    /// further, it may go over the line.
    cut: bool,
    /// The side of the line the chain comes to it from and the side it leaves it to: -1 below, 1 above,
    /// 0 where the chain starts or ends on it.
    sides: [f64; 2],
}

/// Where the chords of one [`Place`] go over the line, once or more often.
#[derive(Debug, Clone, Copy)]
struct Over {
    /// The least and the greatest place.
    at: [f64; 2],
    /// The greatest sine they do it at.
    sine: f64,
}

impl Over {
    /// Both together.
    fn and(self, o: Self) -> Self {
        Self {
            at: [self.at[0].min(o.at[0]), self.at[1].max(o.at[1])],
            sine: self.sine.max(o.sine),
        }
    }
}

impl Place {
    /// The point of it nearest `x` along the edge: where it goes over the line, else any.
    fn beside(&self, x: f64) -> f64 {
        let [lo, hi] = self.over.map_or(self.span, |o| o.at);
        x.clamp(lo, hi)
    }

    /// How far it goes along the edge from `x`, to the farther of its ends.
    fn far(&self, x: f64) -> f64 {
        (self.span[1] - x).max(x - self.span[0])
    }
}

/// Every [`Place`] of `chains` on a line. They come by chain, and along it.
fn places(chains: &[Chain], Level { level, band }: Level, width: f64) -> Vec<Place> {
    let mut out = Vec::new();
    for (c, chain) in chains.iter().enumerate() {
        let high = |p: Point2| (p.y - level) * width;
        let side = |h: f64| if h.abs() <= band { 0.0 } else { h.signum() };
        // the place the chain is on
        let mut on: Option<Place> = None;
        for (i, (&a, &b)) in chain.iter().zip(chain.iter().skip(1)).enumerate() {
            let (p, q) = (high(a), high(b));
            if side(p) * side(q) > 0.0 {
                continue;
            }
            let x = |h: f64| {
                if p == q {
                    a.x
                } else {
                    a.x + (b.x - a.x) * ((h - p) / (q - p)).clamp(0.0, 1.0)
                }
            };
            // where it comes near the line, and where it leaves it
            let ends = [
                if side(p) == 0.0 {
                    a.x
                } else {
                    x(side(p) * band)
                },
                if side(q) == 0.0 {
                    b.x
                } else {
                    x(side(q) * band)
                },
            ];
            let mut place = on.take().unwrap_or_else(|| Place {
                chain: c,
                pieces: [i, i],
                span: [f64::INFINITY, f64::NEG_INFINITY],
                over: None,
                cut: side(p) == 0.0,
                sides: [side(p), 0.0],
            });
            place.pieces[1] = i;
            for x in ends {
                place.span = [place.span[0].min(x), place.span[1].max(x)];
            }
            if (p < 0.0) != (q < 0.0) {
                let sine = (q - p).abs() / fmath::hypot(b.x - a.x, q - p);
                let over = Over {
                    at: [x(0.0); 2],
                    sine,
                };
                place.over = Some(place.over.map_or(over, |o| o.and(over)));
            }
            if side(q) == 0.0 {
                on = Some(place);
            } else {
                place.sides[1] = side(q);
                place.over = place.over.filter(|_| place.sides[0] * side(q) < 0.0);
                out.push(place);
            }
        }
        if let Some(mut place) = on {
            place.over = None;
            place.cut = true;
            out.push(place);
        }
    }
    out
}

/// A line along the edge: at `level`, 0 the edge's and 1 the rail's, and how near it, in mm, a [`Place`]
/// on it is.
#[derive(Debug, Clone, Copy)]
struct Level {
    level: f64,
    band: f64,
}

/// Whether `a` and `b` are one place over again, as a face that is carried on over itself gives it: as
/// far as each stays near the line, all of it lies within `2 tol` of the other's chain. That is the
/// body's resolution, under which two places are one. That the two come over the line near each other
/// shows nothing: where one does it at a small angle, they may be far apart.
fn again(
    chains: &[Chain],
    on: Level,
    width: f64,
    (a, b): (&Place, &Place),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    Ok(along(chains, on, width, (a, b), tol, budget, stop)?
        && along(chains, on, width, (b, a), tol, budget, stop)?)
}

/// Whether all of `b`, as far as it stays near the line, lies within `2 tol` of `a`'s part of its chain.
fn along(
    chains: &[Chain],
    Level { level, band }: Level,
    width: f64,
    (a, b): (&Place, &Place),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (Some(own), Some(other)) = (chains.get(a.chain), chains.get(b.chain)) else {
        return Ok(false);
    };
    let mm = |p: &Point2| Point2::new(p.x, (p.y - level) * width);
    let same = 2.0 * tol;
    // `a`'s part of its chain as far as `b` can follow it, short of `b` on the same chain
    let on = |i: usize| own.get(i).is_some_and(|p| mm(p).y.abs() <= band + same);
    let free = |i: usize| a.chain != b.chain || !(b.pieces[0]..=b.pieces[1]).contains(&i);
    let [mut first, mut last] = a.pieces;
    while first > 0 && on(first) && free(first - 1) {
        pay(0, budget, stop)?;
        first -= 1;
    }
    while last + 2 < own.len() && on(last + 1) && free(last + 1) {
        pay(0, budget, stop)?;
        last += 1;
    }
    pay(last - first + b.pieces[1] - b.pieces[0], budget, stop)?;
    let own: Vec<Point2> = (own.iter().skip(first).take(last + 2 - first))
        .map(mm)
        .collect();
    let mut near: Vec<Point2> = (other.iter())
        .skip(b.pieces[0])
        .take(b.pieces[1] + 2 - b.pieces[0])
        .map(mm)
        .collect();
    // as far as it stays near the line: at its ends it may come from afar
    let clip = |p: Point2, q: Point2| {
        let to = p.y.clamp(-band, band);
        if p.y == to || p.y == q.y {
            p
        } else {
            p + (q - p) * ((to - p.y) / (q.y - p.y)).clamp(0.0, 1.0)
        }
    };
    let ends = match (near.as_slice(), near.len()) {
        ([p, q, ..], n) => {
            (near.get(n - 2).zip(near.last())).map(|(r, s)| [clip(*p, *q), clip(*s, *r)])
        }
        _ => None,
    };
    let Some([start, end]) = ends else {
        return Ok(false);
    };
    if let Some(p) = near.first_mut() {
        *p = start;
    }
    if let Some(p) = near.last_mut() {
        *p = end;
    }
    holds(&own, &near, same, budget, stop)
}

/// Whether every point of the path `other` lies within `same` of the path `own`, shown chord by chord.
fn holds(
    own: &[Point2],
    other: &[Point2],
    same: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    for (&p, &q) in other.iter().zip(other.iter().skip(1)) {
        pay(own.len() / 8, budget, stop)?;
        let apart = |a: f64, b: f64, p: f64, q: f64| {
            a.max(b) < p.min(q) - same || a.min(b) > p.max(q) + same
        };
        // no other chord comes near it
        let near: Vec<(Point2, Point2)> = (own.iter().copied())
            .zip(own.iter().copied().skip(1))
            .filter(|(a, b)| !apart(a.x, b.x, p.x, q.x) && !apart(a.y, b.y, p.y, q.y))
            .collect();
        pay(near.len() * near.len() / 4, budget, stop)?;
        let d = q - p;
        let long = d.dot(d);
        // the distance from a chord has no peak between two points, so the ends of a stretch tell of
        // all of it: from each chord of `own`, between the points beside its own ends
        let beside = |x: Point2| {
            if long > 0.0 {
                ((x - p).dot(d) / long).clamp(0.0, 1.0)
            } else {
                0.0
            }
        };
        let mut stops: Vec<f64> = (near.iter())
            .flat_map(|(a, b)| [beside(*a), beside(*b)])
            .chain([0.0, 1.0])
            .collect();
        stops.sort_by(f64::total_cmp);
        let held = |(s, t): (&f64, &f64)| {
            let (s, t) = (p + d * *s, p + d * *t);
            (near.iter()).any(|chord| off(s, *chord) <= same && off(t, *chord) <= same)
        };
        if !stops.iter().zip(stops.iter().skip(1)).all(held) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where the trim leaves the vertex: the chain, the piece nearest the vertex, and whether it goes along
/// the chain from there or back.
type Start = (usize, usize, bool);

/// Every way the trim may leave the vertex: along every part of the chains that comes within `10 tol` of
/// it, over the support as the rail lies. A part that goes over both ways there, or none, gives two.
/// None at all where no part comes there; `None` where one leaves along the edge, or comes back to the
/// vertex as near as it did before.
fn starts(
    chains: &[Chain],
    width: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Start>>, Halt> {
    /// The least sine between the edge and the trim where it leaves the vertex.
    const FLAT: f64 = 1e-4;
    let mm = |p: Point2| Point2::new(p.x, p.y * width);
    let edge = Level {
        level: 0.0,
        band: 10.0 * tol,
    };
    let mut out = Vec::new();
    for o in places(chains, edge, width) {
        pay(o.pieces[1] - o.pieces[0], budget, stop)?;
        let Some(chain) = chains.get(o.chain) else {
            continue;
        };
        let pieces: Vec<(usize, f64, f64)> = (chain.iter().zip(chain.iter().skip(1)))
            .enumerate()
            .skip(o.pieces[0])
            .take(o.pieces[1] + 1 - o.pieces[0])
            .map(|(i, (a, b))| {
                let (a, b) = (mm(*a), mm(*b));
                let rise = (b.y - a.y) / (b - a).length();
                (i, off(Point2::new(0.0, 0.0), (a, b)), rise.abs())
            })
            .collect();
        let gap = pieces.iter().fold(f64::INFINITY, |g, p| g.min(p.1));
        if gap > 10.0 * tol {
            continue;
        }
        if pieces.iter().any(|p| p.1 <= gap + tol && p.2 < FLAT) {
            return Ok(None);
        }
        // the vertex may be nearest the point two pieces share: then it is on the later one on the way
        // on, and on the earlier one on the way back
        let mut there = (pieces.iter())
            .filter(|p| p.1 <= gap + 1e-3 * tol)
            .map(|p| p.0);
        let Some(first) = there.next() else {
            continue;
        };
        let last = there.next().unwrap_or(first);
        if last > first + 1 || there.next().is_some() {
            return Ok(None);
        }
        let most = o.sides[0].max(o.sides[1]);
        for (side, on) in o.sides.into_iter().zip([false, true]) {
            if side >= most {
                out.push((o.chain, if on { last } else { first }, on));
            }
        }
    }
    Ok(Some(out))
}

/// The trim followed from the vertex one way.
#[derive(Debug)]
struct Way {
    /// The place it ends the blend at, where it does.
    end: Option<Place>,
    /// Its points in mm, as far as it was followed.
    path: Vec<Point2>,
    /// Its length.
    long: f64,
    /// Its highest point, the height as a part of the way to the rail.
    highest: Point2,
    /// As in [`Trim::Lost`].
    rim: bool,
    back: bool,
    parted: bool,
}

/// The trim from `start` up to the first of the places `all` on the rail's line. `None` where it may
/// meet the line there or not, or isn't shown to be simple up to there.
fn follow(
    chains: &[Chain],
    all: &[Place],
    (c, piece, on): Start,
    width: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Way>, Halt> {
    let mm = |p: Point2| Point2::new(p.x, p.y * width);
    let Some(chain) = chains.get(c) else {
        return Ok(None);
    };
    pay(chain.len(), budget, stop)?;
    let last = chain.len() - 1;
    let closed = chain
        .first()
        .zip(chain.last())
        .is_some_and(|(a, b)| (mm(*a) - mm(*b)).length() <= tol);
    // each piece, and the point it goes to: a closed chain comes back to the vertex's own at the end
    let pieces: Vec<usize> = match (on, closed) {
        (true, false) => (piece..last).collect(),
        (true, true) => (piece..last).chain(0..=piece).collect(),
        (false, false) => (0..=piece).rev().collect(),
        (false, true) => (0..=piece).rev().chain((piece..last).rev()).collect(),
    };
    let ahead = pieces.into_iter().filter_map(|i| {
        let (from, to) = if on { (i, i + 1) } else { (i + 1, i) };
        chain.get(from).copied().zip(chain.get(to).map(|&p| (i, p)))
    });
    let mut path = vec![Point2::new(0.0, 0.0)];
    let mut highest = Point2::new(0.0, 0.0);
    let mut back = false;
    let mut inside = false;
    // whether it ends on the rail's line, on the rim
    let mut level = false;
    let mut found = None;
    for (n, (from, (i, p))) in ahead.enumerate() {
        // on the vertex's own piece a place is ahead where that rises to it, else behind the vertex
        let ahead = n > 0 || p.y > from.y;
        if let Some(place) = place_on(all, c, i).filter(|_| ahead) {
            let Some(over) = place.over else {
                if place.cut && !closed {
                    level = true;
                    break;
                }
                // it comes to the line and may meet it there, or not
                return Ok(None);
            };
            found = Some(*place);
            path.push(Point2::new(over.at[0], 1.0));
            break;
        }
        if n > 0 && i == piece {
            break;
        }
        let past = p.y * width < -tol;
        back |= past;
        inside |= past && p.x > 0.0;
        if p.y > highest.y {
            highest = p;
        }
        path.push(p);
    }
    let path: Vec<Point2> = path.into_iter().map(mm).collect();
    let mut end = found.filter(|_| !back);
    if end.is_some() {
        match simple(&path, 2.0 * tol, budget, stop)? {
            Simple::Open => return Ok(None),
            Simple::Crosses => end = None,
            Simple::Shown => {}
        }
    }
    let long = (path.iter().zip(path.iter().skip(1)))
        .map(|(a, b)| (*b - *a).length())
        .sum();
    Ok(Some(Way {
        end,
        path,
        long,
        highest,
        rim: level || (found.is_none() && !back && !closed),
        back: back && found.is_none() && !level,
        parted: inside && found.is_some(),
    }))
}

/// The one way that all of `ways` are. A face carried on over itself gives the trim more than once, and
/// one copy may stop at its rim before another.
///
/// Those that get to the rail count whole, and where none does the longest: each of these has to agree
/// with every other way. `None` where any two don't, so no order of them tells which it is.
fn one_way(
    ways: &[Way],
    chains: &[Chain],
    (top, width, tol): (Level, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Found>, Halt> {
    let ended = ways.iter().any(|w| w.end.is_some());
    let longest = ways.iter().fold(0.0_f64, |l, w| l.max(w.long));
    let whole = |w: &Way| {
        if ended {
            w.end.is_some()
        } else {
            w.long >= longest
        }
    };
    let mut ends = Vec::new();
    let mut lost = None;
    for (i, a) in ways.iter().enumerate().filter(|(_, w)| whole(w)) {
        for (j, b) in ways.iter().enumerate() {
            if i == j {
                continue;
            }
            let same = if let (Some(a), Some(b)) = (&a.end, &b.end) {
                again(chains, top, width, (a, b), tol, budget, stop)?
            } else {
                let short = b.rim && !b.parted;
                let alike = !ended && (a.rim, a.back, a.parted) == (b.rim, b.back, b.parted);
                (short || alike) && holds(&a.path, &b.path, 2.0 * tol, budget, stop)?
            };
            if !same {
                return Ok(None);
            }
        }
        if let Some((place, over)) = a.end.and_then(|p| p.over.map(|over| (p, over))) {
            ends.push((place, over));
            continue;
        }
        // those that get as far are alike in the rest
        let before = match lost {
            Some(Found::Lost { middle, .. }) => middle,
            _ => f64::INFINITY,
        };
        lost = Some(Found::Lost {
            middle: a.highest.x.min(before),
            rim: a.rim,
            back: a.back,
            parted: a.parted,
        });
    }
    Ok(if ends.is_empty() {
        lost
    } else {
        Some(Found::End(ends))
    })
}

/// What the ways from the vertex come to: the place on the rail's line where each of them ends, with
/// where it goes over the line there, or as in [`Trim::Lost`].
#[derive(Debug)]
enum Found {
    End(Vec<(Place, Over)>),
    Lost {
        middle: f64,
        rim: bool,
        back: bool,
        parted: bool,
    },
}

/// [`trim`] of the curves `chains`; `tol` is how far they and the vertex may stand apart.
fn read(
    chains: &[Chain],
    width: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Trim>, Halt> {
    // each piece is looked at for its places on either line
    pay(chains.iter().map(Vec::len).sum(), budget, stop)?;
    // the traced curve stands within `tol` of the trim, and its chords within half of that of it
    let top = Level {
        level: 1.0,
        band: 2.0 * tol,
    };
    let all = places(chains, top, width);
    let Some(starts) = starts(chains, width, tol, budget, stop)? else {
        return Ok(Some(Trim::Unsure));
    };
    if starts.is_empty() {
        return Ok(None);
    }
    // each part of the face at the vertex may be the end's own, so they have to lead to one end
    let mut ways = Vec::with_capacity(starts.len());
    for start in starts {
        let Some(way) = follow(chains, &all, start, width, tol, budget, stop)? else {
            return Ok(Some(Trim::Unsure));
        };
        ways.push(way);
    }
    let Some(found) = one_way(&ways, chains, (top, width, tol), budget, stop)? else {
        return Ok(Some(Trim::Unsure));
    };
    let (middle, rim, back, parted) = match found {
        Found::End(ends) => {
            return beside(chains, &all, &ends, (top, width, tol), budget, stop).map(Some);
        }
        Found::Lost {
            middle,
            rim,
            back,
            parted,
        } => (middle, rim, back, parted),
    };
    // two that are not one place compete, whichever two of them they are
    let over: Vec<&Place> = all.iter().filter(|o| o.over.is_some()).collect();
    let mut met = over.len().min(1);
    'all: for (i, a) in over.iter().enumerate() {
        for b in over.iter().skip(i + 1) {
            if !again(chains, top, width, (a, b), tol, budget, stop)? {
                met = 2;
                break 'all;
            }
        }
    }
    Ok(Some(Trim::Lost {
        met,
        middle,
        rim,
        back,
        parted,
    }))
}

/// The end where all of `ends` are, the places the ways from the vertex come to, with the other places
/// `all` beside it.
///
/// That two places are one over again doesn't carry over to a third: another place may be the same as
/// one of `ends` and not as the next. So it is held against each of them, and where they don't say the
/// same of it, whether it is another crossing isn't known. Nor is it where two that are both the end
/// over again aren't each other's, or where one of them is the same place as another crossing.
fn beside(
    chains: &[Chain],
    all: &[Place],
    ends: &[(Place, Over)],
    (top, width, tol): (Level, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Trim, Halt> {
    let near = (ends.iter()).fold(f64::INFINITY, |x, (_, over)| x.min(over.at[0]));
    // as far as the curve can go over the line there, by any of them
    let mut reach = 0.0_f64;
    // all of them are one place, so it is known as well as the best of them tells it
    let mut known = f64::INFINITY;
    for (place, over) in ends {
        // a trim that turns along the line beside the point where it goes over it goes over it anywhere
        // there: a joint, or a chord, may stand on either side of the line
        let angle = 10.0 * tol / over.sine;
        if place.far(over.at[0]).max(place.far(over.at[1])) > angle {
            return Ok(Trim::Unsure);
        }
        reach = reach.max(place.far(near));
        let most = angle + (over.at[0] - near);
        known = known.min(leeway(
            chains,
            place,
            (near, most),
            (top, width, tol),
            budget,
            stop,
        )?);
    }
    let mut twins: Vec<&Place> = Vec::new();
    let mut rest: Vec<&Place> = Vec::new();
    for o in all {
        pay(ends.len(), budget, stop)?;
        let own = |e: &Place| (o.chain, o.pieces) == (e.chain, e.pieces);
        if ends.iter().any(|(e, _)| own(e)) {
            continue;
        }
        let mut same = None;
        for (end, _) in ends {
            let one = again(chains, top, width, (end, o), tol, budget, stop)?;
            if same.is_some_and(|s| s != one) {
                return Ok(Trim::Unsure);
            }
            same = Some(one);
        }
        if same == Some(true) {
            reach = reach.max(o.far(near));
            twins.push(o);
        } else {
            rest.push(o);
        }
    }
    for (i, a) in twins.iter().enumerate() {
        let others = twins.iter().skip(i + 1).map(|b| (b, true));
        for (b, one) in others.chain(rest.iter().map(|b| (b, false))) {
            if again(chains, top, width, (a, b), tol, budget, stop)? != one {
                return Ok(Trim::Unsure);
            }
        }
    }
    let mut within = known.max(reach);
    let mut others = [f64::NEG_INFINITY, f64::INFINITY];
    for o in rest {
        let gap = (o.span[0] - near).max(near - o.span[1]);
        if gap <= reach {
            // which of the two a crossing is couldn't be told
            return Ok(Trim::Unsure);
        }
        within = within.min(0.5 * (reach + gap));
        let x = o.beside(near);
        if x < near {
            others[0] = others[0].max(x);
        } else {
            others[1] = others[1].min(x);
        }
    }
    Ok(Trim::End {
        near,
        others,
        within,
    })
}

/// How far from `near` along the edge the end at `place` may be if the chords stand `10 tol` off: as far
/// as its chain stays that near the line, and as much again as it may be off. At most `most`, which is
/// what the angle it goes over the line at says: a chord too short to get off the line says nothing by
/// its angle.
///
/// The chain comes from the vertex, so it leaves the line on one side at least; where it stops on the
/// other, it is followed up to there.
fn leeway(
    chains: &[Chain],
    place: &Place,
    (near, most): (f64, f64),
    (Level { level, .. }, width, tol): (Level, f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halt> {
    let Some(chain) = chains.get(place.chain) else {
        return Ok(most);
    };
    let band = 10.0 * tol;
    let high = |p: Point2| (p.y - level) * width;
    let mut far = 0.0_f64;
    for on in [true, false] {
        // the point it goes on from: of the place's last piece, or back from its first
        let mut at = if on {
            place.pieces[1]
        } else {
            place.pieces[0] + 1
        };
        while far + band < most {
            pay(0, budget, stop)?;
            let next = if on { Some(at + 1) } else { at.checked_sub(1) };
            let Some((next, (&a, &b))) =
                next.and_then(|n| Some((n, chain.get(at).zip(chain.get(n))?)))
            else {
                break;
            };
            let (p, q) = (high(a), high(b));
            let leaves = q.abs() > band;
            let x = if leaves {
                a.x + (b.x - a.x) * ((q.signum() * band - p) / (q - p)).clamp(0.0, 1.0)
            } else {
                b.x
            };
            far = far.max((x - near).abs());
            if leaves {
                break;
            }
            at = next;
        }
    }
    Ok(most.min(far + band))
}

/// The place of `all` that piece `i` of chain `c` is on: they come by chain and along it, no two on one
/// piece.
fn place_on(all: &[Place], c: usize, i: usize) -> Option<&Place> {
    let first = all.partition_point(|o| (o.chain, o.pieces[1]) < (c, i));
    all.get(first).filter(|o| o.chain == c && o.pieces[0] <= i)
}

/// Whether a path meets itself.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Simple {
    /// It doesn't, by more than is known of it, but for a loop too small to tell ([`simple`]).
    Shown,
    /// Two of its chords cross.
    Crosses,
    /// Two of its parts come too near each other to tell, or it runs back on itself.
    Open,
}

/// Whether the path along `points`, known to `band`, meets itself.
///
/// A stretch whose chords all go one way, within less than half a turn, can't: it is read as one. So
/// two such stretches have to stay apart, but for the joint they share.
///
/// That is shown of the path without its steps of half of `band` or less, which has no point further
/// than that from one of the path's own. Those steps can hold a loop the shorter path doesn't have, but
/// only one that stays within 15 times `band` of where it closes. Two points of one stretch that are
/// one point of the path are within `band` on the shorter one, and that gets on by at least 0.07 of its
/// length there. Two stretches come that near only at their joint, where they part at `TURN` or more.
/// Such a loop is not told.
fn simple(points: &[Point2], band: f64, budget: &mut Budget, stop: &Stop) -> Result<Simple, Halt> {
    /// The angle the chords of one stretch are within, short of half a turn.
    const ONE_WAY: f64 = 3.0;
    /// The least angle between two chords at a joint, where one stretch ends and the next begins.
    const TURN: f64 = 0.1;
    pay(points.len(), budget, stop)?;
    // a chord as short as the path is known has no direction to tell
    let mut path: Vec<Point2> = Vec::with_capacity(points.len());
    for &p in points {
        if path.last().is_none_or(|&q| (p - q).length() > 0.5 * band) {
            path.push(p);
        }
    }
    let chords: Vec<(Point2, Point2)> = (path.iter().copied())
        .zip(path.iter().copied().skip(1))
        .collect();
    // the stretch each chord is on
    let mut stretch = Vec::with_capacity(chords.len());
    let (mut n, mut first, mut turned) = (0_usize, None, [0.0_f64; 2]);
    for &(a, b) in &chords {
        let d = b - a;
        let from: Vec2 = *first.get_or_insert(d);
        let turn = fmath::atan2(from.cross(d), from.dot(d));
        turned = [turned[0].min(turn), turned[1].max(turn)];
        if turned[1] - turned[0] > ONE_WAY {
            n += 1;
            first = Some(d);
            turned = [0.0, 0.0];
        }
        stretch.push(n);
    }
    if n == 0 {
        return Ok(Simple::Shown);
    }
    let mut open = false;
    for (i, (&(a, b), k)) in chords.iter().zip(&stretch).enumerate() {
        pay((chords.len() - i) / 8, budget, stop)?;
        for (j, (&(p, q), l)) in chords.iter().zip(&stretch).enumerate().skip(i + 1) {
            if k == l {
                continue;
            }
            if j == i + 1 {
                // back along itself
                let (d, e) = (a - b, q - p);
                open |= fmath::atan2(d.cross(e).abs(), d.dot(e)) < TURN;
            } else if across((a, b), (p, q)) {
                return Ok(Simple::Crosses);
            } else {
                let apart = [(p, (a, b)), (q, (a, b)), (a, (p, q)), (b, (p, q))];
                open |= apart.iter().any(|&(x, over)| off(x, over) <= band);
            }
        }
    }
    Ok(if open { Simple::Open } else { Simple::Shown })
}

/// Whether two chords cross between their ends.
fn across((a, b): (Point2, Point2), (p, q): (Point2, Point2)) -> bool {
    let side = |a: Point2, b: Point2, p: Point2| (b - a).cross(p - a);
    side(a, b, p) * side(a, b, q) < 0.0 && side(p, q, a) * side(p, q, b) < 0.0
}

/// How far `x` is from a chord.
fn off(x: Point2, (a, b): (Point2, Point2)) -> f64 {
    let d = b - a;
    let t = ((x - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
    (x - a - d * t).length()
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// The least and greatest knots, and those of the hump between.
    const HUMP: [f64; 5] = [0.02, 0.06, 0.1, 0.14, 0.18];

    /// The sheet `(x, x + a B(x), z)`, `z` from 0 to 1 and `x` from -1 to 5, `B` the cubic B-spline
    /// hump on [0.02, 0.18] (review 1411O's).
    fn sheet(a: f64) -> Surface {
        let mut knots = vec![-1.0; 4];
        knots.extend(HUMP);
        knots.extend([5.0; 4]);
        let mut points = Vec::new();
        for i in 0..9 {
            let x = (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
            let y = if i == 4 { x + a } else { x };
            points.extend([[x, y, 0.0], [x, y, 1.0]]);
        }
        let ku = KnotVector::new(3, knots).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(9, 2, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
    }

    /// The hump's height at `x`: the uniform cubic B-spline.
    fn hump(x: f64) -> f64 {
        let t = (x - HUMP[0]) / 0.04;
        let cube = |s: f64| {
            if t > s {
                (t - s) * (t - s) * (t - s)
            } else {
                0.0
            }
        };
        if t >= 4.0 {
            return 0.0;
        }
        (cube(0.0) - 4.0 * cube(1.0) + 6.0 * cube(2.0) - 4.0 * cube(3.0)) / 6.0
    }

    /// A sheet that folds on its way ends a blend of any size at the first place its trim reaches,
    /// as one that doesn't fold: with no hump to speak of, one that turns back, and a higher one.
    /// The crossing followed from the vertex by the size was lost at 0.25 and found again at 4.
    #[test]
    fn a_folding_sheet_ends_a_blend_of_any_size() {
        let res = Resolution::default();
        for a in [0.01, 0.12, 0.18] {
            let face = sheet(a);
            let on = Extent2d::from_bounds(-1.0, 0.0, 5.0, 1.0).unwrap();
            for d in [0.16, 0.19, 0.25, 1.0, 4.0] {
                let rail = Rail {
                    vertex: Point3::new(0.0, 0.0, 0.5),
                    inward: Vec3::X,
                    over: Vec3::new(0.0, d, 0.0),
                    reach: 10.0,
                };
                let got = trim(
                    (&face, &on),
                    &rail,
                    res,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                let got = got.map_err(|_| "halted").unwrap();
                // every root of x + a B(x) = d, in order
                let high = |i: i32| {
                    let x = f64::from(i) * 1e-5;
                    x + a * hump(x) >= d
                };
                let roots: Vec<f64> = (0..400_001)
                    .filter(|&i| high(i) != high(i + 1))
                    .map(|i| f64::from(i) * 1e-5)
                    .collect();
                let Some(Trim::End { near, others, .. }) = got else {
                    panic!("a {a} d {d}: {got:?}, roots {roots:?}");
                };
                assert!(
                    (near - roots[0]).abs() < 1e-4,
                    "a {a} d {d}: {near}, {roots:?}"
                );
                assert_eq!(others[0], f64::NEG_INFINITY);
                let next = roots.get(1).copied().unwrap_or(f64::INFINITY);
                assert!(
                    others[1] == next || (others[1] - next).abs() < 1e-4,
                    "a {a} d {d}: {others:?}, {roots:?}"
                );
            }
        }
    }

    /// Every order of `n` things.
    fn orders(n: usize) -> Vec<Vec<usize>> {
        if n == 0 {
            return vec![vec![]];
        }
        let less = orders(n - 1);
        let put = |at: usize| {
            less.iter().map(move |o| {
                let mut o = o.clone();
                o.insert(at, n - 1);
                o
            })
        };
        (0..n).flat_map(put).collect()
    }

    /// Whether two answers are one but for the last digits.
    fn alike(a: Option<Trim>, b: Option<Trim>) -> bool {
        let near = |a: f64, b: f64| a == b || (a - b).abs() < 1e-9;
        match (a, b) {
            (
                Some(Trim::End {
                    near: a,
                    others: [p, q],
                    within: v,
                }),
                Some(Trim::End {
                    near: b,
                    others: [r, s],
                    within: w,
                }),
            ) => near(a, b) && near(p, r) && near(q, s) && near(v, w),
            (
                Some(Trim::Lost {
                    met: a,
                    middle: p,
                    rim: r,
                    back: b,
                    parted: d,
                }),
                Some(Trim::Lost {
                    met,
                    middle,
                    rim,
                    back,
                    parted,
                }),
            ) => near(p, middle) && (a, r, b, d) == (met, rim, back, parted),
            (a, b) => a == b,
        }
    }

    /// What is read of the chains with tolerance `tol`: the same in every order of them, and
    /// whichever way each runs.
    #[track_caller]
    fn at(chains: &[&[(f64, f64)]], tol: f64) -> Option<Trim> {
        let mut said = None;
        for order in orders(chains.len()) {
            for turned in 0..1_u32 << chains.len() {
                let mut all: Vec<Chain> = Vec::new();
                for &i in &order {
                    let mut chain: Chain =
                        chains[i].iter().map(|&(x, y)| Point2::new(x, y)).collect();
                    if turned >> i & 1 == 1 {
                        chain.reverse();
                    }
                    all.push(chain);
                }
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let got = joined(all, 1.0, tol, &mut budget, &stop)
                    .and_then(|all| read(&all, 1.0, tol, &mut budget, &stop))
                    .map_err(|_| "halted")
                    .unwrap();
                let first = *said.get_or_insert(got);
                assert!(
                    alike(first, got),
                    "{order:?} {turned:b}: {first:?}, {got:?}"
                );
            }
        }
        said.flatten()
    }

    #[track_caller]
    fn of(chains: &[&[(f64, f64)]]) -> Option<Trim> {
        at(chains, 1e-6)
    }

    /// Review 1415K's: two parts of the face within the resolution of each other at the vertex, which go
    /// on to the rail on either side of it. Neither is the end, however near they are.
    #[test]
    fn two_parts_that_leave_the_vertex_together_have_no_end() {
        let t = 5e-6;
        for g in [0.0, 0.3 * t, 0.75 * t, 1.1 * t, 3.0 * t] {
            let right = [(g, -0.2), (g, 0.2), (1.0, 1.2)];
            let left = [(-g, -0.4), (-g, 0.2), (-1.0, 1.2)];
            assert_eq!(at(&[&right, &left], t), Some(Trim::Unsure), "{g}");
            // the same end by both, one part stopping at its rim before the other
            let copy = [(-g, -0.4), (-g, 0.2), (1.0, 1.2)];
            let short = [(-g, -0.4), (-g, 0.2), (0.5 - g, 0.7)];
            for part in [&copy, &short] {
                let got = at(&[&right, part], t);
                if g <= 0.75 * t {
                    let near = matches!(got, Some(Trim::End { near, others: [a, b], .. })
                        if (near - 0.8).abs() < 1e-5 && a.is_infinite() && b.is_infinite());
                    assert!(near, "{g}: {got:?}");
                }
            }
            // and none by any of three
            assert_eq!(at(&[&right, &left, &copy], t), Some(Trim::Unsure), "{g}");
        }
        // one that comes down to the vertex and goes up again
        let dip = [(-1.0, 1.2), (0.0, 0.0), (1.0, 1.2)];
        assert_eq!(at(&[&dip], t), Some(Trim::Unsure));
        // nor where it is a closed one, which goes over the rail on both sides of the vertex
        let ring = [(0.0, 0.0), (1.0, 1.2), (0.0, 1.4), (-1.0, 1.2), (0.0, 0.0)];
        assert_eq!(at(&[&ring], t), Some(Trim::Unsure));
    }

    /// Review 1416C's: two pieces whose ends meet on either side of the rail's line, the second nearly along
    /// it. Where the trim goes over the line can't be told, whichever end is taken for the joint.
    #[test]
    fn a_joint_across_the_rails_line_is_neither_end() {
        let t = 5e-6;
        for gap in [0.0, 0.1, 0.4] {
            let up = [(0.0, -0.2), (0.0, 1.0 + gap * t)];
            for rise in [6.0, 200.0] {
                let flat = [(0.0, 1.0 - gap * t), (1.0, 1.0 + rise * t)];
                assert_eq!(at(&[&up, &flat], t), Some(Trim::Unsure), "{gap} {rise}");
            }
            // one that goes on at an angle ends there
            let on = [(0.0, 1.0 - gap * t), (1.0, 2.0)];
            let got = at(&[&up, &on], t);
            assert!(
                matches!(got, Some(Trim::End { near, .. }) if near.abs() <= t),
                "{gap}: {got:?}"
            );
        }
        // the same where a closed one closes
        let ring = [
            (0.0, 1.0 + 0.4 * t),
            (0.0, -0.2),
            (3.0, -0.2),
            (3.0, 1.5),
            (1.0, 1.0 + 200.0 * t),
            (0.0, 1.0 - 0.4 * t),
        ];
        assert_eq!(at(&[&ring], t), Some(Trim::Unsure));
    }

    /// Review 1416C's: two parts that go apart and come together again before the rail, alike in length and
    /// end, and a third that stops on one of them.
    #[test]
    fn a_part_that_stops_on_one_of_two_ways_tells_no_end() {
        let a = [(0.0, -0.2), (0.0, 0.2), (0.2, 0.5), (0.0, 0.8), (0.0, 1.3)];
        let b = [(0.0, -0.3), (0.0, 0.2), (-0.2, 0.5), (0.0, 0.8), (0.0, 1.4)];
        let c = [(0.0, -0.4), (0.0, 0.2), (0.1, 0.35)];
        for t in [1e-6, 5e-6] {
            assert_eq!(at(&[&a, &b, &c], t), Some(Trim::Unsure));
            for (one, want) in [(&a, 0.0), (&b, 0.0)] {
                let got = at(&[one], t);
                assert!(
                    matches!(got, Some(Trim::End { near, .. }) if near == want),
                    "{got:?}"
                );
            }
        }
    }

    /// The same points on the other side of the vertex.
    fn mirrored(chain: &[(f64, f64)]) -> Vec<(f64, f64)> {
        chain.iter().map(|&(x, y)| (-x, y)).collect()
    }

    /// Review 1417F's: two ways that are one end, and a third part beside them that is the same place as
    /// the one and not as the other. Whether it is another crossing isn't known, whichever comes first.
    ///
    /// At the top of the band, `2t` over the line, B is at `1.6t`. So C, at `-d t`, stays within `2t` of B
    /// up to `d` = 0.4, and of A up to 2.
    #[test]
    fn a_place_is_held_against_every_way_to_the_end() {
        let t = 5e-6;
        let a = [(0.0, -0.2), (0.0, 1.3)];
        let b = [(0.0, -0.3), (0.0, 1.0), (0.32, 1.4)];
        for d in (0..60)
            .map(|k| 0.05 * f64::from(k) + 0.01)
            .chain([0.0, 1.55, 1.8, 2.4])
        {
            let c = [(-d * t, 0.7), (-d * t, 1.5)];
            let there = at(&[&a, &b, &c], t);
            let turned = at(&[&mirrored(&a), &mirrored(&b), &mirrored(&c)], t);
            for (got, side) in [(there, 0), (turned, 1)] {
                match got {
                    Some(Trim::End { others, .. }) if others.iter().all(|x| x.is_infinite()) => {
                        assert!(d < 0.4, "{d}: {got:?}");
                    }
                    Some(Trim::End { others, within, .. }) => {
                        assert!(d > 2.0, "{d}: {got:?}");
                        assert!((others[side].abs() - d * t).abs() < 1e-12, "{d}: {got:?}");
                        assert!(others[1 - side].is_infinite(), "{d}: {got:?}");
                        assert!(within < d * t, "{d}: {got:?}");
                    }
                    _ => {
                        assert_eq!(got, Some(Trim::Unsure), "{d}");
                        assert!(d > 0.4 && d < 2.0, "{d}");
                    }
                }
            }
        }
    }

    /// Of two ways to one end, one goes over the line steeply and then runs along it for longer than its
    /// angle there explains, and the other does it at that small angle. Neither may speak for the other,
    /// whichever goes over the line first along the edge.
    #[test]
    fn every_way_to_the_end_has_to_show_its_angle() {
        let t = 5e-6;
        let turns_at = |y: f64, low: f64| {
            [
                (0.0, low),
                (0.0, 1.0 + y * t),
                (1.0, 1.0 + 1.9 * t),
                (1.0, 2.0),
            ]
        };
        let (steep, flat) = (turns_at(0.1, -0.2), turns_at(-0.1, -0.3));
        for [steep, flat] in [
            [steep.to_vec(), flat.to_vec()],
            [mirrored(&steep), mirrored(&flat)],
        ] {
            assert_eq!(at(&[&steep], t), Some(Trim::Unsure));
            let alone = at(&[&flat], t);
            assert!(
                matches!(alone, Some(Trim::End { within, .. }) if within > 0.9),
                "{alone:?}"
            );
            assert_eq!(at(&[&steep, &flat], t), Some(Trim::Unsure));
        }
    }

    /// Review 1418F's: two other places that are each the same as the end and not as each other. C and D go
    /// along the line beside the trim, at `g t` under and over it, so they are `2 g t` apart. With the
    /// trim's last chord gone they compete without it.
    #[test]
    fn two_places_that_are_the_end_have_to_be_each_others() {
        let t = 5e-6;
        let a = [
            (0.0, -0.2),
            (0.0, 0.5),
            (-3.0, 0.9),
            (-3.0, 1.0 - 6.0 * t),
            (3.0, 1.0 + 6.0 * t),
        ];
        let line = |g: f64, x: f64| (x, 1.0 + (2.0 * x + g) * t);
        for (g, want) in [(0.9, 1), (1.9, 2), (2.1, 2)] {
            let c = [line(-g, -2.5), line(-g, 3.5)];
            let d = [line(g, -2.7), line(g, 3.7)];
            for turned in [false, true] {
                let of = |p: &[(f64, f64)]| if turned { mirrored(p) } else { p.to_vec() };
                let (a, c, d) = (of(&a), of(&c), of(&d));
                let got = at(&[&a, &c, &d], t);
                if want == 1 {
                    let end = matches!(got, Some(Trim::End { near, others: [p, q], .. })
                        if near.abs() < 1e-9 && p.is_infinite() && q.is_infinite());
                    assert!(end, "{g}: {got:?}");
                } else {
                    assert_eq!(got, Some(Trim::Unsure), "{g}");
                }
                let got = at(&[&a[..4], &c, &d], t);
                assert!(
                    matches!(got, Some(Trim::Lost { met, .. }) if met == want),
                    "{g}: {got:?}"
                );
            }
        }
    }

    /// A crossing told from the end, and not from another place that is the end over again.
    #[test]
    fn a_crossing_beside_a_twin_of_the_end_tells_no_end() {
        let t = 5e-6;
        let a = [(0.0, -0.2), (0.0, 1.3)];
        let twin = [(1.8 * t, 0.7), (1.8 * t, 1.5)];
        for (d, told) in [(2.2, false), (3.7, false), (3.9, true), (6.0, true)] {
            let c = [(d * t, 0.8), (d * t, 1.4)];
            for turned in [false, true] {
                let of = |p: &[(f64, f64)]| if turned { mirrored(p) } else { p.to_vec() };
                let got = at(&[&of(&a), &of(&twin), &of(&c)], t);
                if told {
                    let Some(Trim::End {
                        near,
                        others,
                        within,
                    }) = got
                    else {
                        panic!("{d}: {got:?}")
                    };
                    let other = others[usize::from(!turned)];
                    assert!(
                        near == 0.0 && (other.abs() - d * t).abs() < 1e-12,
                        "{got:?}"
                    );
                    assert!(within >= 1.8 * t && within < d * t, "{d}: {got:?}");
                } else {
                    assert_eq!(got, Some(Trim::Unsure), "{d}");
                }
            }
        }
    }

    /// Review 1418F's: two ways 5e-6 apart, one with a chord of that length at the slope `h` where it goes
    /// over the line. However small that is, the end is known to a few times the tolerance.
    #[test]
    fn a_short_chord_along_the_line_opens_no_window() {
        let t = 5e-6;
        let a = [(0.0, -0.2), (0.0, 1.3)];
        for h in [1e-6, 1e-4, 0.01] {
            let b = [(0.0, -0.3), (0.0, 1.0 - h * t), (t, 1.0), (t, 1.5)];
            for (a, b) in [(a.to_vec(), b.to_vec()), (mirrored(&a), mirrored(&b))] {
                for chains in [vec![&a[..], &b[..]], vec![&b[..]]] {
                    let got = at(&chains, t);
                    let Some(Trim::End {
                        near,
                        others,
                        within,
                    }) = got
                    else {
                        panic!("{h}: {got:?}")
                    };
                    assert!(near.abs() <= t && others.iter().all(|x| x.is_infinite()));
                    // it covers both, and no more than what is known of a steep one beside
                    assert!(within >= 10.0 * t - 1e-12, "{h}: {got:?}");
                    assert!(within <= 11.0 * t + 1e-12, "{h}: {got:?}");
                }
            }
        }
        // one that does run along the line is known no better than that, whatever the length of the
        // chord that goes over it
        for long in [1e-3, 0.1, 1.0] {
            let b = [
                (0.0, -0.3),
                (0.0, 1.0 - 1e-6 * t),
                (t, 1.0),
                (long, 1.0 + 1.9 * t),
                (long, 1.5),
            ];
            for b in [b.to_vec(), mirrored(&b)] {
                let got = at(&[&b], t);
                assert!(
                    matches!(got, Some(Trim::End { within, .. })
                        if within >= long - t && within <= long + 11.0 * t),
                    "{long}: {got:?}"
                );
            }
        }
    }

    /// The walks beside the end are paid for, by the chords they pass, and look at the stop.
    #[test]
    fn the_walk_along_the_line_is_paid() {
        let t = 5e-6;
        let top = Level {
            level: 1.0,
            band: 2.0 * t,
        };
        let walk = |n: u32, budget: &mut Budget, stop: &Stop| {
            // it goes over the line, and then on along it between the two bands
            let mut chain = vec![Point2::new(0.0, 0.0), Point2::new(0.0, 1.0 + 5.0 * t)];
            chain.extend((1..=n).map(|i| Point2::new(f64::from(i) / f64::from(n), 1.0 + 5.0 * t)));
            let chains = [chain];
            let all = places(&chains, top, 1.0);
            assert_eq!(all.len(), 1);
            leeway(&chains, &all[0], (0.0, 5.0), (top, 1.0, t), budget, stop)
        };
        for n in [50, 200] {
            // the way in, the way over, the chords along it, and the look past its end
            let used = u64::from(n) + 3;
            let got = walk(n, &mut Budget::new(used), &Stop::new());
            assert!(matches!(got, Ok(x) if (x - 1.0 - 10.0 * t).abs() < 1e-12));
            let short = walk(n, &mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(Halt::Exhausted(_))));
        }
        let stopped = Stop::new();
        stopped.set();
        let got = walk(50, &mut Budget::unlimited(), &stopped);
        assert!(matches!(got, Err(Halt::Stopped)));
    }

    /// A place beside the end that goes over the line three times is as near as the nearest of them, on
    /// either side of the end.
    #[test]
    fn a_place_that_goes_over_the_line_again_stands_where_it_is_nearest() {
        let t = 5e-6;
        let trim = [(0.0, -0.2), (0.0, 1.3)];
        for side in [1.0, -1.0] {
            let part = [
                (side * 2.0, 0.7),
                (side * 2.0, 1.0 + t),
                (side * 3.0, 1.0 - t),
                (side * 4.0, 1.0 + t),
                (side * 4.0, 1.4),
            ];
            let got = at(&[&trim, &part], t);
            let Some(Trim::End { others, .. }) = got else {
                panic!("{got:?}")
            };
            let seen = if side > 0.0 { others[1] } else { others[0] };
            assert!((seen - 2.0 * side).abs() < 1e-9, "{got:?}");
        }
    }

    /// Chains made of points beside the vertex and the rail's line, a part of the tolerance off either
    /// way, whole and in pieces: `at` asks every order and every reversal of each set.
    #[test]
    fn no_order_of_the_chains_matters() {
        let t = 5e-6;
        // a fixed row of numbers from 0 to 1
        let mut seed = 7_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            f64::from(u32::try_from(seed >> 40).unwrap()) / f64::from(1_u32 << 24)
        };
        let mut told = [0_usize; 3];
        for round in 0..400 {
            let mut chains: Vec<Vec<(f64, f64)>> = Vec::new();
            // one of five parts of the tolerance
            let off = |n: f64| {
                let parts = [0.2, 0.4, 0.6, 0.8].iter().filter(|p| n > **p).count();
                [0.0, 0.3, 0.75, 1.5, 4.0][parts] * t
            };
            while chains.len() < 1 + round % 4 {
                let mut chain = vec![(off(next()) - off(next()), -0.2 - 0.1 * next())];
                chain.push((off(next()) - off(next()), off(next()) - off(next())));
                chain.push((next() - 0.5, 0.2 + 0.6 * next()));
                if next() < 0.7 {
                    let n = next();
                    let x = if n < 0.4 {
                        0.3
                    } else if n < 0.7 {
                        0.3 + 1.5 * t
                    } else {
                        -0.3
                    };
                    chain.push((x, 1.0 + off(next()) - off(next())));
                    chain.push((x + next() - 0.5, 1.0 + [2.0 * t, 40.0 * t, 0.4][round % 3]));
                }
                if next() < 0.4 && chains.len() < 3 {
                    // in two, with the ends less than the tolerance apart
                    let rest = chain.split_off(chain.len() - 2);
                    let (x, y) = rest[0];
                    chain.push((x + 0.3 * t * next(), y - 0.3 * t * next()));
                    chains.push(rest);
                }
                chains.push(chain);
            }
            let all: Vec<&[(f64, f64)]> = chains.iter().map(Vec::as_slice).collect();
            match at(&all, t) {
                Some(Trim::End { .. }) => told[0] += 1,
                Some(Trim::Lost { .. }) => told[1] += 1,
                Some(Trim::Unsure) | None => told[2] += 1,
            }
        }
        // the row holds enough of each kind
        assert!(told.iter().all(|n| *n > 20), "{told:?}");
    }

    /// Review 1415K's: of three crossings a little apart, the middle one is the same as either as near as
    /// can be told, and the outer two are not. They compete, in whatever order they come.
    #[test]
    fn three_crossings_in_a_row_are_not_one() {
        let t = 5e-6;
        let trim = [(0.0, -0.21), (0.0, 0.6)];
        for (d, want) in [(0.8 * t, 1), (1.5 * t, 2), (2.1 * t, 2)] {
            let x = |i: i32| 3.0 + f64::from(i) * d;
            let a = [(x(0), 0.6), (x(0), 1.4)];
            let b = [(x(1), 0.7), (x(1), 1.3)];
            let c = [(x(2), 0.8), (x(2), 1.2)];
            let got = at(&[&trim, &a, &b, &c], t);
            assert!(
                matches!(got, Some(Trim::Lost { met, rim: true, back: false, parted: false, .. })
                    if met == want),
                "{d}: {got:?}"
            );
        }
    }

    /// Three pieces that end near one point, of which the outer two are too far apart to be one end, are
    /// not joined; and a closed trim in two pieces reads the same wherever they meet.
    #[test]
    fn pieces_are_joined_alike_in_every_order() {
        let t = 5e-6;
        let low = [(0.0, -0.2), (0.0, 0.5)];
        let ends = [0.9 * t, 1.8 * t].map(|x| [(x, 0.5), (1.0, 1.5)]);
        let got = at(&[&low, &ends[0], &ends[1]], t);
        assert!(matches!(got, Some(Trim::Lost { rim: true, .. })), "{got:?}");
        // it is cut on the rail's line, and at the vertex
        for (cut, other) in [(1.0, 0.5), (0.0, 0.5), (1.0, 0.0), (0.4, 0.7)] {
            let left = |y: f64| (0.1 * y, y);
            let right = |y: f64| (3.0, y);
            let up = [left(cut), left(1.3), right(1.3), right(other)];
            let down = [left(cut), left(-0.2), right(-0.2), right(other)];
            let got = at(&[&up, &down], t);
            let end = matches!(got, Some(Trim::End { near, others: [a, b], .. })
                if (near - 0.1).abs() < 1e-9 && a.is_infinite() && b == 3.0);
            assert!(end, "{cut} {other}: {got:?}");
        }
    }

    /// The other places the line meets the face, on the trim past its end or on another part.
    #[test]
    fn the_other_crossings_stand_beside_the_end() {
        let trim = [
            (0.5, -0.3),
            (-0.5, 0.3),
            (-1.0, 1.2),
            (-4.0, 1.2),
            (-5.0, 0.8),
        ];
        let part = [(2.0, 0.7), (2.0, 1.3)];
        let Some(Trim::End { near, others, .. }) = of(&[&trim, &part]) else {
            panic!("no end")
        };
        assert!((near + 0.888_888).abs() < 1e-5, "{near}");
        assert!(
            (others[0] + 4.5).abs() < 1e-9 && others[1] == 2.0,
            "{others:?}"
        );
    }

    /// Review 1414L's: the trim goes over the line at 10 at a slope of 1e-4, and another part of the face
    /// does so upright beside it, however near and whichever of the two comes first. It is another
    /// place as long as it can be told from the end, and there is no end where it can't.
    #[test]
    fn a_crossing_near_a_flat_one_is_another_place() {
        let trim = [(0.0, 0.0), (0.0, 0.999), (10.03, 1.000_003), (10.03, 2.0)];
        for k in [10.022, 10.025, 10.09, 10.12, 12.0, 9.97, 9.9, 5.0] {
            let part = [(k, 1.0 - 4e-6), (k, 2.0)];
            let long = [(k, 0.1), (k, 2.0)];
            for part in [part, long] {
                for chains in [[&trim[..], &part], [&part, &trim]] {
                    let Some(Trim::End {
                        near,
                        others,
                        within,
                    }) = of(&chains)
                    else {
                        panic!("{k}: no end")
                    };
                    assert!((near - 10.0).abs() < 1e-9, "{k}: {near}");
                    let side = usize::from(k > near);
                    assert!((others[side] - k).abs() < 1e-12, "{k}: {others:?}");
                    assert!(others[1 - side].is_infinite(), "{k}: {others:?}");
                    assert!(within < (k - near).abs(), "{k}: {within}");
                    assert!(within >= 0.02 - 1e-9, "{k}: {within}");
                }
            }
        }
        for k in [10.0, 10.01, 9.99] {
            let part = [(k, 0.1), (k, 2.0)];
            assert_eq!(of(&[&trim, &part]), Some(Trim::Unsure), "{k}");
            assert_eq!(of(&[&part, &trim]), Some(Trim::Unsure), "{k}");
        }
    }

    /// A face carried on over itself gives its places again, by other chords and as near as they are
    /// known. The same places are no others, flat or steep, and they are met once.
    #[test]
    fn the_same_place_over_again_is_no_other() {
        let trim = [(0.0, -0.2), (0.0, 0.999), (10.03, 1.000_003), (10.03, 2.0)];
        let lap = |up: f64| {
            [
                (3.0, 0.999 + 3.0 * 1.000_003e-4 + up),
                (9.0, 0.999 + 9.0 * 1.000_003e-4 + up),
                (10.03, 1.000_003 + up),
                (10.03, 1.7),
            ]
        };
        for up in [0.0, 1e-6, -1e-6] {
            let lap = lap(up);
            for chains in [[&trim[..], &lap], [&lap, &trim]] {
                let got = of(&chains);
                let Some(Trim::End { near, others, .. }) = got else {
                    panic!("{up}: {got:?}")
                };
                assert!((near - 10.0).abs() < 1e-3, "{up}: {near}");
                assert_eq!(others, [f64::NEG_INFINITY, f64::INFINITY], "{up}");
            }
        }
        // too far off for one part, too near to tell which is which, and farther
        let apart = lap(5e-6);
        for chains in [[&trim[..], &apart], [&apart, &trim]] {
            let got = of(&chains);
            assert!(
                matches!(got, Some(Trim::End { others, .. }) if (others[0] - 9.95).abs() < 1e-3),
                "{got:?}"
            );
        }
        let apart = lap(3e-6);
        assert_eq!(of(&[&trim, &apart]), Some(Trim::Unsure));
        assert_eq!(of(&[&apart, &trim]), Some(Trim::Unsure));
        // of a trim that ends short of the rail
        let short = [(0.0, -0.3), (0.0, 0.6)];
        for (x, met) in [(3.0, 1), (3.000_001, 1), (3.000_006, 2), (3.1, 2)] {
            let (far, more) = ([(3.0, 0.9), (3.0, 1.1)], [(x, 0.8), (x, 1.2)]);
            for chains in [[&short[..], &far, &more], [&more, &far, &short]] {
                let got = of(&chains);
                assert!(
                    matches!(got, Some(Trim::Lost { met: m, .. }) if m == met),
                    "{x}: {got:?}"
                );
            }
        }
    }

    /// A trim that goes over the line, a hair past it and back: the way back is another place.
    #[test]
    fn a_way_back_beside_the_end_is_another_place() {
        let trim = [(0.0, -0.2), (0.0, 0.9), (1.0, 1.000_004), (1.1, 0.9)];
        let mut other = trim;
        other.reverse();
        for trim in [trim, other] {
            let got = of(&[&trim]);
            let Some(Trim::End {
                near,
                others,
                within,
            }) = got
            else {
                panic!("{got:?}")
            };
            assert!((near - 0.999_96).abs() < 1e-6, "{near}");
            assert!((others[1] - 1.000_004).abs() < 1e-6, "{others:?}");
            assert!(within < others[1] - near, "{within}");
        }
    }

    /// Another part of the face as near the vertex as the trim itself: which one ends the blend isn't
    /// told. The same part over again is no other.
    #[test]
    fn two_parts_at_the_vertex_have_no_end() {
        let trim = [(0.0, -0.2), (0.0, 2.0)];
        // one that goes through the vertex another way, and one that starts there
        for (to, lost) in [((0.3, 0.3), true), ((0.01, 0.3), true), ((0.0, 0.3), false)] {
            let from: (f64, f64) = to;
            let through = [(-from.0, -from.1), to];
            let start = [(0.0, 0.0), to];
            for part in [&through[..], &start] {
                for chains in [[&trim[..], part], [part, &trim]] {
                    assert_eq!(of(&chains) == Some(Trim::Unsure), lost, "{part:?}");
                }
            }
        }
        for (x, lost) in [(0.0, false), (1e-6, false), (5e-6, true), (2e-5, false)] {
            let part = [(x, -0.3), (x, 0.4)];
            for chains in [[&trim[..], &part], [&part, &trim]] {
                let got = of(&chains);
                if lost {
                    assert_eq!(got, Some(Trim::Unsure), "{x}");
                } else {
                    assert!(got.is_some(), "{x}");
                }
            }
        }
    }

    /// A trim that turns back over the edge, one that crosses itself on its way, one that ends short
    /// of the rail, and a face that only grazes the edge.
    #[test]
    fn a_trim_that_is_no_end_is_told_as_one() {
        let back = [(0.2, -0.3), (-0.4, 0.6), (-1.0, -0.3)];
        assert_eq!(
            of(&[&back]),
            Some(Trim::Lost {
                met: 0,
                middle: -0.4,
                rim: false,
                back: true,
                parted: false
            })
        );
        let twice = [
            (0.0, -0.1),
            (0.0, 0.6),
            (-1.0, 0.6),
            (-1.0, 0.3),
            (0.5, 0.3),
            (0.5, 1.2),
        ];
        assert!(matches!(
            of(&[&twice]),
            Some(Trim::Lost {
                met: 1,
                rim: false,
                back: false,
                ..
            })
        ));
        // over the edge again on its way, out of the body and into it
        let dips = |s: f64| {
            [
                (-0.3 * s, -0.3),
                (0.3 * s, 0.3),
                (0.6 * s, -0.2),
                (1.5 * s, 1.3),
            ]
        };
        for (s, inside) in [(-1.0, false), (1.0, true)] {
            assert!(matches!(
                of(&[&dips(s)]),
                Some(Trim::Lost { met: 1, rim: false, back: false, parted, .. }) if parted == inside
            ));
        }
        let short = [(0.2, -0.3), (-0.4, 0.6)];
        // one that ends on the line itself: the face carried on further tells
        // whether or not it went over the edge before
        let level = [(0.2, -0.5), (-0.4, 1.0)];
        let dipped = [(-0.3, -0.3), (0.3, 0.3), (0.6, -0.2), (1.5, 1.0)];
        for trim in [&level[..], &dipped] {
            assert!(matches!(
                of(&[trim]),
                Some(Trim::Lost {
                    met: 0,
                    rim: true,
                    back: false,
                    ..
                })
            ));
        }
        let far = [(-3.0, 0.9), (-3.0, 1.1)];
        assert!(matches!(
            of(&[&short, &far]),
            Some(Trim::Lost {
                met: 1,
                rim: true,
                back: false,
                ..
            })
        ));
        assert_eq!(of(&[&[(-1.0, 0.0), (1.0, 0.0)]]), Some(Trim::Unsure));
        assert_eq!(of(&[&[(3.0, -0.3), (3.0, 1.3)]]), None);
        assert_eq!(of(&[]), None);
    }

    /// Review 1412Y's net: `y = 10 + 0.008 (512 u^3 - u)`, `u = x - 1/16`, from `x = 0` on, which meets
    /// `y = 10` at `u = 0` and `1 / sqrt(512)` either side. The first eighth of its span is straight at
    /// its middle, though it goes over the line there and comes back.
    #[test]
    fn the_first_of_three_near_crossings_is_the_end() {
        let (w, s) = (10.0, 0.008);
        let poles = [
            (-1.0, 0.0),
            (-2.0 / 3.0, 3.333),
            (-1.0 / 3.0, 6.666),
            (0.0, w - s / 16.0),
            (1.0 / 3.0, w + s * (5.0 / 3.0 - 1.0 / 16.0)),
            (2.0 / 3.0, w + s * (10.0 / 3.0 - 32.0 - 1.0 / 16.0)),
            (1.0, w + s * (421.0 - 1.0 / 16.0)),
        ];
        let points = poles
            .iter()
            .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        let knots = vec![-1.0, -1.0, -1.0, -1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let ku = KnotVector::new(3, knots).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(7, 2, points).unwrap();
        let face = Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()));
        let root = 1.0 / 512.0_f64.sqrt();
        // the hump above the line is `s u (1 - 512 u^2)`, at most this high
        let hump = s * 2.0 / 3.0 * (1.0 / 1536.0_f64).sqrt();
        let at = |d: f64| {
            let rail = Rail {
                vertex: Point3::new(-1.0, 0.0, 0.5),
                inward: Vec3::X,
                over: Vec3::new(0.0, d, 0.0),
                reach: 20.0,
            };
            trim(
                (&face, &Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap()),
                &rail,
                Resolution::default(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .map_err(|_| "halted")
            .unwrap()
        };
        let Some(Trim::End {
            near,
            others,
            within,
        }) = at(w)
        else {
            panic!("{:?}", at(w))
        };
        let first = 1.0625 - root;
        assert!(
            (near - first).abs() <= within && within < 0.02,
            "{near}, {within}"
        );
        assert!((near - first).abs() < 1e-3, "{near}");
        assert_eq!(others[0], f64::NEG_INFINITY);
        assert!((others[1] - 1.0625).abs() < 2e-3, "{others:?}");
        // a line that only touches the hump: it may be met there, or not
        assert_eq!(at(w + hump), Some(Trim::Unsure));
        // and one well over it is met once
        assert!(matches!(
            at(w + 2.0 * hump),
            Some(Trim::End { near, others, .. })
                if near > first + 2.0 * root && others == [f64::NEG_INFINITY, f64::INFINITY]
        ));
    }

    /// A path that runs back over itself is no simple one, nor is one whose parts come within what is
    /// known of them. One that turns round and stays clear is.
    #[test]
    fn a_path_that_runs_back_on_itself_is_not_shown_simple() {
        let of = |path: &[(f64, f64)]| {
            let path: Vec<Point2> = path.iter().map(|&(x, y)| Point2::new(x, y)).collect();
            simple(&path, 1e-5, &mut Budget::unlimited(), &Stop::new())
                .map_err(|_| "halted")
                .unwrap()
        };
        let doubled = [(0.0, 0.0), (2.0, 0.5), (1.0, 0.25), (4.0, 1.0)];
        assert_eq!(of(&doubled), Simple::Open);
        // nearly back along itself: what is known of the two chords overlaps far from their joint
        let spike = |wide: f64| [(0.0, 0.0), (2.0, 0.0), (0.0, wide), (-1.0, 3.0)];
        assert_eq!(of(&spike(0.02)), Simple::Open);
        assert_eq!(of(&spike(0.4)), Simple::Shown);
        let hook = |gap: f64| [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, gap)];
        assert_eq!(of(&hook(1e-6)), Simple::Open);
        assert_eq!(of(&hook(0.0)), Simple::Open);
        assert_eq!(of(&hook(-0.1)), Simple::Crosses);
        assert_eq!(of(&hook(1e-3)), Simple::Shown);
        // the turn of a tight round, in chords of the length the reader makes
        let turn: Vec<(f64, f64)> = (0..=60)
            .map(|i| f64::from(i) * 0.06)
            .map(|a| (1e-2 * fmath::sin(a), 1e-2 * fmath::cos(a)))
            .collect();
        assert_eq!(of(&turn), Simple::Shown);
    }

    /// Review 1414L's: a loop across a step no longer than the path is known is told or not, by that
    /// step's length.
    #[test]
    fn a_loop_as_small_as_the_path_is_known_is_not_told() {
        for (step, want) in [(0.9e-6, Simple::Shown), (1.1e-6, Simple::Crosses)] {
            let path = [(0.0, 0.0), (0.0, 1.0), (step, 1.0), (-0.02, 0.9)];
            let path = path.map(|(x, y)| Point2::new(x, y));
            let got = simple(&path, 2e-6, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(got.map_err(|_| "halted").unwrap(), want, "{step}");
        }
    }

    /// Both readers look at the stop, and pay for a curve's knots before they copy them.
    #[test]
    fn a_stop_and_a_spent_budget_end_the_reading() {
        let knots = KnotVector::new(1, vec![-1.0, -1.0, 0.0, 5.0, 5.0]).unwrap();
        let points = vec![[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [5.0, 0.0, 0.0]];
        let line = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        let curve = Curve::Nurbs(Arc::new(line));
        let over = Extent1d::new(-1.0, 5.0).unwrap();
        let stopped = Stop::new();
        stopped.set();
        let read = |budget: &mut Budget, stop: &Stop| chords(&curve, over, 1e-6, budget, stop);
        assert!(matches!(
            read(&mut Budget::unlimited(), &stopped),
            Err(Halt::Stopped)
        ));
        assert!(matches!(
            read(&mut Budget::new(0), &Stop::new()),
            Err(Halt::Exhausted(_))
        ));
        let path = [Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)];
        assert!(matches!(
            simple(&path, 1e-5, &mut Budget::unlimited(), &stopped),
            Err(Halt::Stopped)
        ));
    }
}
