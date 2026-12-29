// Written for solidcorex. Apache-2.0.
//! Which stretches of an old edge stand over the holes of an end (rows PF11338, PF11339).
//!
//! A boss on a plate stands in a hole of the plate's top. The raised top takes the boss in, and the boss's edges are not
//! gone round. That holds for the stretch that stands over the hole or on its rim, and for no more of the edge: a long
//! one may cross a small hole.
//!
//! - A stretch is told whole where every rim is further from the foot of its middle than it reaches from there. On a
//!   rim it is where that distance and the reach together are within the resolution. A line along a straight rim, and
//!   a circle along a round one, is told by how far off the rim's line or circle it can be over the stretch: for circles
//!   centre, radius, lean and what the rim leaves open count together ([`Cling`]). Else it is halved.
//! - A piece far shorter than the resolution that is still not told crosses the border of the exemption. It goes with
//!   a stretch beside it that is not exempt, and where there is none it is kept, with doubt.
//! - What exempts a stretch is measured from the rim itself, and enclosed ([`Cling`]), or it allows for what
//!   the coordinates of a point are rounded by where the body stands ([`grain`]). Where they are too coarse to
//!   tell, the stretch is kept, with doubt.
//! - What is not told after [`ASKS`] stretches of one edge is [`Over::Unread`], and no exemption.
//! - Work: a box round a stretch is paid for by the spans of the curve that it walks ([`walked`]), before it is made.
use std::f64::consts::{PI, TAU};

use scx_bodyq::BodyqError;
use scx_brep::{Brep, Edge, EdgeShape, Face, FaceId, FaceRecord, PaidRegion, Use, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::Exhausted;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

use super::Meter;
use crate::error::LocalError;

/// How many stretches of one edge are asked for.
const ASKS: usize = 256;

/// The part of the resolution that a stretch still not told is not halved below.
pub(super) const BORDER: f64 = 0.125;

/// How many times the resolution a stretch reaches that is halved on where it may run along a rim.
const SHORT: f64 = 8.;

/// Where a stretch stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Over {
    /// Over a hole or on its rim, all of it.
    Hole,
    /// Over no hole, but for less than the resolution at its ends.
    Beside,
    /// Not told, and far shorter than the resolution.
    Border,
    Unread,
}

/// The holes of a flat face, each read once.
pub(super) struct Holes<'a> {
    body: &'a Brep,
    end: FaceId,
    /// The plane without each hole.
    regions: Vec<PaidRegion>,
    /// Each rim edge with where it starts and ends along `axis`, by where it starts.
    rims: Vec<([f64; 2], Edge<'a>)>,
    /// The way the rims spread most, and the longest of them along it.
    axis: Vec3,
    longest: f64,
    /// Whether some loop was not told for a hole or the outline.
    unread: bool,
    /// A ball round all the rims.
    centre: Point3,
    radius: f64,
}

/// An error of a read: a halt is one, any other says nothing.
fn halted(e: &BodyqError) -> Result<(), LocalError> {
    match e {
        BodyqError::Cancelled => Err(LocalError::Stopped),
        BodyqError::Exhausted { limit } => {
            Err(CurveError::Exhausted(Exhausted { limit: *limit }).into())
        }
        _ => Ok(()),
    }
}

/// The stored points that a walk along `curve` from `a` to `b` reads: those of the spans it comes to.
pub(super) fn walked(curve: &Curve, [a, b]: [f64; 2]) -> usize {
    let Curve::Nurbs(n) = curve else {
        return 1;
    };
    // perf: two searches of the knots, no walk.
    let from = n.knots().partition_point(|&k| k <= a);
    let to = n.knots().partition_point(|&k| k < b);
    1 + n.degree() + to.saturating_sub(from)
}

/// Some roundings, as a part of what is rounded.
const FEW: f64 = 32. * f64::EPSILON;

/// What the coordinates of a point computed near `points` may be rounded by.
pub(super) fn grain(points: &[Point3]) -> f64 {
    let most = |m: f64, p: &Point3| m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
    FEW * points.iter().fold(0., most)
}

/// `curve` over `[a, b]` as seen from `about`, enclosed: for a line or a conic to the size of what is between them, not of
/// their coordinates.
fn from(curve: &Curve, [a, b]: [f64; 2], about: Point3) -> Vec3<Ivl> {
    if matches!(curve, Curve::Nurbs(_)) && a < b {
        // perf: the hull is tighter than the interval evaluation.
        return curve.enclose_over(a, b) - about.map(Ivl::from);
    }
    curve.point_about(Ivl::new(a, b), about)
}

/// `v` without its part along `ahead`, enclosed.
fn level(v: Vec3<Ivl>, ahead: Vec3) -> Vec3<Ivl> {
    let ahead = ahead.map(Ivl::from);
    v - ahead * (v.dot(ahead) / ahead.norm_squared())
}

/// The corners, as seen from `about`, of a box round `curve` over `[a, b]`, paid for before it is made.
pub(super) fn corners(
    curve: &Curve,
    [a, b]: [f64; 2],
    about: Point3,
    meter: &mut Meter<'_>,
) -> Result<impl Iterator<Item = Vec3> + use<>, LocalError> {
    meter.spend(walked(curve, [a, b]))?;
    let c = from(curve, [a, b], about);
    Ok((0..8).map(move |i| {
        let of = |bit: usize, x: Ivl| if i & bit == 0 { x.lo } else { x.hi };
        Vec3::new(of(1, c.x), of(2, c.y), of(4, c.z))
    }))
}

/// The least and the greatest corner of the box round `points`.
fn around(points: impl Iterator<Item = Point3>) -> [Point3; 2] {
    let far = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    points.fold([far, Point3::ORIGIN - far.to_vec()], |[l, h], p| {
        [
            Point3::new(l.x.min(p.x), l.y.min(p.y), l.z.min(p.z)),
            Point3::new(h.x.max(p.x), h.y.max(p.y), h.z.max(p.z)),
        ]
    })
}

impl<'a> Holes<'a> {
    /// The holes of `end`. A face of one loop has none.
    pub(super) fn of(
        body: &'a Brep,
        end: Face<'a>,
        meter: &mut Meter<'_>,
    ) -> Result<Self, LocalError> {
        let mut out = Self {
            body,
            end: end.id(),
            regions: Vec::new(),
            rims: Vec::new(),
            axis: Vec3::X,
            longest: 0.,
            unread: false,
            centre: Point3::ORIGIN,
            radius: 0.,
        };
        let rec = end.record();
        if rec.loops.len() < 2 {
            return Ok(out);
        }
        let mut rims: Vec<Edge<'a>> = Vec::new();
        for (l, lp) in end.loops().zip(&rec.loops) {
            meter.spend(1 + lp.uses.len())?;
            let alone = FaceRecord::new(rec.surface.clone(), rec.sides, vec![lp.clone()]);
            let alone = PaidRegion::read(alone, &mut |n| pay(meter, n))?;
            match alone.is_bounded() {
                Some(true) => {}
                Some(false) => {
                    out.regions.push(alone);
                    rims.extend(l.uses().map(Use::edge));
                }
                None => out.unread = true,
            }
        }
        let mut boxes = Vec::with_capacity(rims.len());
        for e in &rims {
            boxes.push(match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    let over = [interval.min(), interval.max()];
                    let all = corners(curve, over, Point3::ORIGIN, meter)?;
                    around(all.map(Vec3::to_point))
                }
                EdgeShape::Collapsed => around([e.start().point()].into_iter()),
            });
        }
        if boxes.is_empty() {
            return Ok(out);
        }
        let [l, h] = around(boxes.iter().flatten().copied());
        let size = h - l;
        out.centre = l + size * 0.5;
        out.radius = 0.5 * size.length();
        out.axis = if size.x >= size.y && size.x >= size.z {
            Vec3::X
        } else if size.y >= size.z {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let along = |p: Point3| p.to_vec().dot(out.axis);
        out.rims = boxes
            .iter()
            .zip(rims)
            .map(|(&[l, h], e)| ([along(l), along(h)], e))
            .collect();
        out.longest = out.rims.iter().map(|([l, h], _)| h - l).fold(0., f64::max);
        out.rims.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]));
        Ok(out)
    }

    /// `[a, b]` of `curve` cut into the stretches that are not over a hole, each with whether it may be. `foot` takes a
    /// point back onto the end along `ahead`.
    pub(super) fn beside(
        &self,
        curve: &Curve,
        [a, b]: [f64; 2],
        ahead: Vec3,
        foot: impl Fn(Point3) -> Point3,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<([f64; 2], bool)>, LocalError> {
        if self.unread {
            return Ok(vec![([a, b], true)]);
        }
        if self.rims.is_empty() {
            return Ok(vec![([a, b], false)]);
        }
        let mut out: Vec<([f64; 2], bool)> = Vec::new();
        let mut last = None;
        let (mut next, mut asks) = (vec![[a, b]], 0);
        while let Some([a, b]) = next.pop() {
            asks += 1;
            let told = if asks > ASKS {
                Some(Over::Unread)
            } else {
                self.over(curve, [a, b], ahead, &foot, zone, meter)?
            };
            let Some(told) = told else {
                let m = 0.5 * (a + b);
                next.extend([[m, b], [a, m]]);
                continue;
            };
            match (told, out.last_mut()) {
                (Over::Hole, _) => {}
                // The last one kept goes on.
                (_, Some((known, _))) if last == Some(told) => known[1] = b,
                (Over::Border, Some((known, _))) if last == Some(Over::Beside) => {
                    known[1] = b;
                    continue;
                }
                (Over::Beside, Some((known, doubt))) if last == Some(Over::Border) => {
                    (known[1], *doubt) = (b, false);
                }
                _ => out.push(([a, b], told != Over::Beside)),
            }
            last = Some(told);
        }
        Ok(out)
    }

    /// Where the whole stretch stands, `None` where it is to be halved.
    fn over(
        &self,
        curve: &Curve,
        [a, b]: [f64; 2],
        ahead: Vec3,
        foot: impl Fn(Point3) -> Point3,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Option<Over>, LocalError> {
        let m = 0.5 * (a + b);
        // The middle as it is rounded: what is said of it is said of a point beside the curve, and `reach` counts from there.
        let at = curve.point(m);
        let reach = corners(curve, [a, b], at, meter)?
            .map(|c| c - ahead * c.dot(ahead))
            .map(Vec3::length)
            .fold(0., f64::max);
        let from = at;
        let at = foot(at);
        let edge = self.centre + Vec3::new(1., 1., 1.) * self.radius;
        let grain = grain(&[from, at, self.centre, edge]);
        // How far a foot of the stretch may be from that of its middle, as that is rounded.
        let reach = reach + grain;
        if at.distance(self.centre) > self.radius + reach + zone {
            return Ok(Some(Over::Beside));
        }
        // Only what is no further than the stretch reaches matters.
        let far = reach.max(zone);
        let x = at.to_vec().dot(self.axis);
        let from = self
            .rims
            .partition_point(|(r, _)| r[0] < x - far - self.longest);
        let mut near: Option<(f64, Edge<'a>)> = None;
        for &([_, to], e) in self
            .rims
            .iter()
            .skip(from)
            .take_while(|(r, _)| r[0] <= x + far)
        {
            meter.spend(1)?;
            if to < x - far {
                continue;
            }
            if let Some(c) = Cling::of(curve, [a, b], e, ahead) {
                if c.within(zone) {
                    return Ok(Some(Over::Hole));
                }
                // The side is asked of the middle as it is rounded, which must not be across the rim.
                if c.clear(zone + grain) {
                    continue;
                }
            }
            let Some(d) = self.rim_gap(e, at, meter)? else {
                return Ok(Some(Over::Unread));
            };
            if near.is_none_or(|(n, _)| d < n) {
                near = Some((d, e));
            }
        }
        let Some((gap, rim)) = near.filter(|n| n.0 <= far) else {
            return self.side(at, zone, meter).map(Some);
        };
        if gap + reach <= zone {
            return Ok(Some(Over::Hole));
        }
        if reach <= BORDER * zone {
            return Ok(Some(Over::Border));
        }
        // Halving comes to nothing below what the coordinates are rounded by.
        if reach <= 2. * grain {
            return Ok(Some(Over::Unread));
        }
        if gap > zone || Cling::of(curve, [a, b], rim, ahead).is_some() {
            return Ok(None);
        }
        // The middle is on a rim. It may run along it.
        for t in [a, b] {
            match self.rim_gap(rim, foot(curve.point(t)), meter)? {
                Some(d) if d <= zone => {}
                Some(_) => return Ok(None),
                None => return Ok(Some(Over::Unread)),
            }
        }
        // A short one, as at a corner of the hole, is told by a few more halvings. For a long one that may run along
        // the rim they would not end.
        Ok((reach > SHORT * zone).then_some(Over::Unread))
    }

    fn rim_gap(
        &self,
        e: Edge<'_>,
        p: Point3,
        meter: &mut Meter<'_>,
    ) -> Result<Option<f64>, LocalError> {
        meter.spend(1)?;
        match scx_bodyq::edge_distance(self.body, e.id(), p, meter.budget, meter.stop) {
            Ok(d) => Ok(Some(d.mm())),
            Err(e) => halted(&e).map(|()| None),
        }
    }

    /// Where `p` on the end's plane, off every rim, stands.
    fn side(&self, p: Point3, zone: f64, meter: &mut Meter<'_>) -> Result<Over, LocalError> {
        meter.spend(1)?;
        let uv = match scx_bodyq::face_uv(self.body, self.end, p, meter.budget, meter.stop) {
            Ok(x) if x.gap.mm() <= zone => x.uv,
            // A net that ends short of `p` has no hole there.
            Ok(_) => return Ok(Over::Beside),
            Err(e) => return halted(&e).map(|()| Over::Unread),
        };
        let Some(cell) = Extent2d::from_point(uv) else {
            return Ok(Over::Unread);
        };
        let mut told = Over::Beside;
        for r in &self.regions {
            match r.side_cell(cell, &mut |n| pay(meter, n))? {
                Some(UvSide::Outside) => return Ok(Over::Hole),
                Some(UvSide::Inside) => {}
                Some(UvSide::Near) | None => told = Over::Unread,
            }
        }
        Ok(told)
    }
}

fn pay(meter: &mut Meter<'_>, n: u64) -> Result<(), LocalError> {
    meter.spend(usize::try_from(n).unwrap_or(usize::MAX))
}

/// A stretch beside a rim, both seen along the end's way: a circle beside a round one, or a line beside a straight one.
///
/// All of it is enclosed, and taken from the rim's centre or its start: a point's own coordinates would be rounded by
/// where the body stands, and not by how large the hole is.
struct Cling {
    /// How far off the rim's circle or line the feet are, at the least and at the most, one side being more than 0.
    off: Ivl,
    /// How far the feet run on past the ends of the rim along it, at the most.
    past: f64,
}

impl Cling {
    /// `None` for any other pair, and where that is not told.
    fn of(curve: &Curve, over: [f64; 2], rim: Edge<'_>, ahead: Vec3) -> Option<Self> {
        Self::round(curve, over, rim, ahead).or_else(|| Self::straight(curve, over, rim, ahead))
    }

    /// Two circles. With the foot at `q` from the rim's centre, `e` how far the two centres are apart, `R` the circle's
    /// radius and `k`, `s` the cosine and the sine of its lean, `|q|` is in `[R k - e, R + e]`, and over a unit of angle it
    /// changes by no more than `R (e + R s^2 / 2) / (R k - e)`. `None` too where the feet may come to the rim's centre.
    fn round(curve: &Curve, [a, b]: [f64; 2], rim: Edge<'_>, ahead: Vec3) -> Option<Self> {
        let Curve::Circle(c) = curve else {
            return None;
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(r),
            interval,
        } = rim.shape()
        else {
            return None;
        };
        let lean = |z: Vec3| {
            let (z, ahead) = (z.map(Ivl::from), ahead.map(Ivl::from));
            (z.dot(ahead), z.cross(ahead).norm())
        };
        let most = |x: f64| Ivl::new(0., x);
        let (size, rim_size) = (Ivl::from(c.radius().mm()), Ivl::from(r.radius().mm()));
        let centre = r.frame().origin();
        let apart = c.frame().origin().map(Ivl::from) - centre.map(Ivl::from);
        let e = level(apart, ahead).norm();
        let (k, s) = lean(c.frame().z().into());
        // The frames are square, and `ahead` a unit, to some roundings.
        let slack = Ivl::from(FEW) * (size + rim_size);
        let least = (size * Ivl::from(k.mig()) - e - slack).lo;
        if least.is_nan() || least <= 0. {
            return None;
        }
        // From the middle as it is rounded to either end.
        let m = 0.5 * (a + b);
        let half = Ivl::difference(b, m).hi.max(Ivl::difference(m, a).hi);
        let speed = size / Ivl::from(least);
        let q = level(from(curve, [m, m], centre), ahead);
        let at = q.norm();
        let drift = Ivl::from(half) * speed * (e + Ivl::from(0.5) * size * s.square());
        // The rim leans too: its feet are off its own circle by its radius times 1 - k, and turned by no more
        // than the square of its lean.
        let (_, rs) = lean(r.frame().z().into());
        let own = most((rim_size * rs.square() + slack).hi);
        let lo = (Ivl::from(least.max((at - drift).lo)) - rim_size - own).lo;
        let hi = (Ivl::from((size + e).hi.min((at + drift).hi)) - rim_size + own).hi;
        // The way to the middle foot is known as well as the foot is for its distance.
        let [x, y] = [r.frame().x(), r.frame().y()].map(|v| q.dot(Vec3::from(v).map(Ivl::from)));
        let wide_of = |v: Ivl| v.hi - v.lo;
        let turn = fmath::atan2(r.sense().sign() * y.mid(), x.mid());
        let blur = 2. * (wide_of(x) + wide_of(y)) / least;
        let (mid, wide) = (
            0.5 * (interval.min() + interval.max()),
            0.5 * (interval.max() - interval.min()),
        );
        let round = (turn - mid).rem_euclid(TAU);
        let few = FEW * (TAU + mid.abs());
        let round = round.min(TAU - round) + blur + few;
        let run = round + ((Ivl::from(half) * speed) + rs.square()).hi;
        // No place on the circle is further from both ends of the rim than the middle of what it leaves open.
        let past = (run - wide).min(PI - wide + few).max(0.);
        let past = (Ivl::from(past) * rim_size).hi;
        (lo <= hi && past.is_finite()).then_some(Self {
            off: Ivl::new(lo, hi),
            past,
        })
    }

    /// Two lines. How far one is off the other, and along it, runs evenly between the ends of the stretch.
    fn straight(curve: &Curve, over: [f64; 2], rim: Edge<'_>, ahead: Vec3) -> Option<Self> {
        let EdgeShape::Curve {
            curve: line,
            interval,
        } = rim.shape()
        else {
            return None;
        };
        curve.as_line()?;
        line.as_line()?;
        let start = rim.start().point();
        let at = |c: &Curve, t: f64| level(from(c, [t, t], start), ahead);
        let (p, q) = (at(line, interval.min()), at(line, interval.max()));
        let long = (q - p).norm();
        let way = (q - p).unit()?;
        let side = ahead.map(Ivl::from).cross(way);
        let (mut off, mut past): (Option<Ivl>, f64) = (None, 0.);
        for t in over {
            let v = at(curve, t) - p;
            // `ahead` is a unit to some roundings.
            let slack = FEW * v.norm().hi;
            let (o, along) = (v.dot(side) + Ivl::new(-slack, slack), v.dot(way));
            if !o.is_finite() || !along.is_finite() {
                return None;
            }
            off = Some(off.map_or(o, |x| x.hull(o)));
            past = past.max(-along.lo).max((along - long).hi);
        }
        off.map(|off| Self { off, past })
    }

    /// Whether every foot is within `zone` of the rim.
    fn within(&self, zone: f64) -> bool {
        (Ivl::from(self.off.mag()) + Ivl::from(self.past)).hi <= zone
    }

    /// Whether every foot is further than `zone` from the rim, on one side of it.
    fn clear(&self, zone: f64) -> bool {
        self.off.lo > zone || self.off.hi < -zone
    }
}
