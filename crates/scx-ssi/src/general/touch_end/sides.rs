// Written for solidcorex. Apache-2.0.
//! Where the sides of the two extents cross the surfaces' curves inside a stated end's proved disc
//! (row PF7109).
//!
//! The rim of the disc ([`TouchEnd::held`]) is crossed once by each arm of the touch, and a curve
//! that a side cuts short inside the disc has its end there, not at the rim: a side may cut a piece
//! out of a curve with both its ends on it, which the rim never sees. What the disc holds is known
//! only once every such end is. No curve over the disc is closed, so each piece of one inside both
//! extents has two ends, each on the rim or on a side: the arms that lead into the extents and the
//! crossings counted here are all of them.
//!
//! Along a side the difference `f` of the two surfaces' heights over the disc's plane
//! ([`Disc::over`]) is read piece by piece. Each has a sign of `f`, or one of its derivative along the
//! side; a run of the second kind between two signs has one zero where they differ and none where
//! they do not. A side for which that is not proved leaves the count unknown, and so the disc without
//! a chart: no square is then left to the end.

use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::patch::Jet1;

use super::super::cover::Chart;
use super::super::march::seam;
use super::{TouchEnd, four_ways};

/// How many equal pieces a side's way across the disc is read in at first.
const PARTS: u32 = 16;

/// How often one of those is halved at most: down to a sixteen-thousandth of the way across.
const HALVED: u32 = 10;

/// The difference of the two surfaces' heights over a disc of a plane, first minus second.
#[derive(Clone, Copy, Debug)]
pub(super) struct Disc {
    /// The plane's origin.
    from: Point3,
    /// Its two directions and its normal.
    frame: [Vec3<Ivl>; 3],
    /// The difference at the origin, its gradient there, and its Hessian over the disc.
    level: Ivl,
    slope: [Ivl; 2],
    form: [Ivl; 3],
}

/// What the part of a piece of a side in the disc was read as.
enum Read {
    /// Not in the disc, or within the end's own reach, which is the end.
    Off,
    /// The sign of the difference.
    Sign(i32),
    /// The sign of its derivative along the side, and where the piece is on the plane.
    Way(i32, [Ivl; 2]),
    /// None of these: the piece is too long to tell.
    Long,
}

fn iv(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

fn sign(x: Ivl) -> i32 {
    i32::from(x.lo > 0.0) - i32::from(x.hi < 0.0)
}

/// `h x`, for a symmetric `h`.
fn times([h11, h12, h22]: [Ivl; 3], [x, y]: [Ivl; 2]) -> [Ivl; 2] {
    [h11 * x + h12 * y, h12 * x + h22 * y]
}

fn dot([a, b]: [Ivl; 2], [x, y]: [Ivl; 2]) -> Ivl {
    a * x + b * y
}

/// The jet at one point of the parameters, enclosed.
fn jet_at(s: &Surface, uv: Point2) -> Option<Jet1> {
    s.jet1_over(Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y)?)
}

impl Disc {
    /// The disc about `from` in the plane of `frame`, the forms of the two surfaces over it being
    /// `ha` and `hb`, and their difference `form`; read from their feet `uv`.
    pub(super) fn new(
        [a, b]: [&Surface; 2],
        uv: [Point2; 2],
        (from, frame): (Point3, [Vec3; 3]),
        [ha, hb]: [[Ivl; 3]; 2],
        form: [Ivl; 3],
    ) -> Option<Self> {
        let mut disc = Self {
            from,
            frame: frame.map(iv),
            level: Ivl::from(0.0),
            slope: [Ivl::from(0.0); 2],
            form,
        };
        // the height at the origin and its gradient there, from those at the foot beside it
        let read = |s: &Surface, uv: Point2, h: [Ivl; 3]| {
            let j = jet_at(s, uv)?;
            let [e1, e2, n] = disc.frame;
            let up = j.su.cross(j.sv);
            if sign(up.dot(n)) == 0 {
                return None;
            }
            let zero = Ivl::from(0.0);
            let slope = [e1, e2].map(|e| zero - up.dot(e) / up.dot(n));
            let (x, z) = disc.place(&j);
            let bend = times(h, x);
            let level = z - dot(slope, x) + Ivl::from(0.5) * dot(x, bend);
            Some((level, [slope[0] - bend[0], slope[1] - bend[1]]))
        };
        let ((za, ga), (zb, gb)) = (read(a, uv[0], ha)?, read(b, uv[1], hb)?);
        disc.level = za - zb;
        disc.slope = [ga[0] - gb[0], ga[1] - gb[1]];
        Some(disc)
    }

    /// Where the point of `j` is over the plane, and its height.
    fn place(&self, j: &Jet1) -> ([Ivl; 2], Ivl) {
        let d = j.p - iv(Vec3::new(self.from.x, self.from.y, self.from.z));
        let [e1, e2, n] = self.frame;
        ([d.dot(e1), d.dot(e2)], d.dot(n))
    }

    /// The difference, and its gradient, at each of the places `x` that is in the disc.
    fn over(&self, x: [Ivl; 2]) -> (Ivl, [Ivl; 2]) {
        let [h11, h12, h22] = self.form;
        let (half, [p, q]) = (Ivl::from(0.5), x);
        let bend = half * (h11 * p.square() + h22 * q.square()) + h12 * p * q;
        let [gx, gy] = times(self.form, x);
        let slope = [self.slope[0] + gx, self.slope[1] + gy];
        (self.level + dot(self.slope, x) + bend, slope)
    }

    /// Whether the curves run on from the reach of the end `t` as its four arms, each crossing every
    /// circle about it from there on once ([`four_ways`]): what a side cuts short within that reach is
    /// then the end itself.
    fn ends_in(&self, t: &TouchEnd) -> bool {
        let to = iv(t.point - self.from);
        let [e1, e2, _] = self.frame;
        let (f, [gx, gy]) = self.over([to.dot(e1), to.dot(e2)]);
        let slope = (gx.square() + gy.square()).sqrt();
        // the plane's circle lies inside the reach: the surfaces lean by less than a fifth
        four_ways(
            self.form,
            Ivl::from(f.mag()),
            Ivl::from(slope.mag()),
            0.98 * t.err,
        )
    }
}

/// How many ends the surfaces' curves have on the sides of the extents `e` inside the proved disc of
/// the stated end `t`, over the boxes `charts` of the parameters; `None` where that is not proved.
///
/// Where the curves run into the end itself ([`Disc::ends_in`]) they end there, and it is 0: a side
/// that then crosses one farther out is none proved.
// perf: up to `PARTS` enclosures of a surface's first partials a side that crosses the disc, more only
// where a curve crosses it: about 40 for the two a round of radius 0.25 at a touch has.
pub(super) fn ends(
    disc: &Disc,
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    charts: &[Chart; 2],
    t: &TouchEnd,
    res: f64,
) -> Option<usize> {
    let own = if disc.ends_in(t) { t.err } else { 0.0 };
    let mut count = 0;
    for k in 0..2 {
        let (at, on) = (*s.get(k)?, *e.get(k)?);
        let (over, on_other) = (*s.get(1 - k)?, *e.get(1 - k)?);
        let (chart, other) = (charts.get(k)?, charts.get(1 - k)?);
        let foot = if k == 0 { t.uv[1] } else { t.uv[0] };
        for axis in 0..2 {
            if seam(at, on, axis, res) {
                continue;
            }
            for side in sides(at, on, chart, axis, res) {
                for x in crossings(disc, at, &side, t, own)? {
                    if inside(disc, over, on_other, other, foot, x, res)? {
                        count += 1;
                    }
                }
            }
        }
    }
    (own == 0.0 || count == 0).then_some(count)
}

/// A side of an extent where it crosses a box of the parameters.
struct Side {
    axis: usize,
    at: f64,
    /// The other parameter's range on it.
    along: [f64; 2],
}

impl Side {
    fn part(&self, lo: f64, hi: f64) -> Option<Extent2d> {
        if self.axis == 0 {
            Extent2d::from_bounds(self.at, lo, self.at, hi)
        } else {
            Extent2d::from_bounds(lo, self.at, hi, self.at)
        }
    }
}

/// An extent's range along `axis`.
fn range(e: &Extent2d, axis: usize) -> [f64; 2] {
    if axis == 0 {
        [e.x_min(), e.x_max()]
    } else {
        [e.y_min(), e.y_max()]
    }
}

/// The sides of `e` across `axis` that cross the box `chart` holds, each as far as the extent has it.
fn sides(s: &Surface, e: &Extent2d, chart: &Chart, axis: usize, res: f64) -> Vec<Side> {
    let [lo, hi] = range(&chart.holds, axis);
    let [mut from, mut to] = range(&chart.holds, 1 - axis);
    // past a seam the extent goes on
    if !seam(s, e, 1 - axis, res) {
        let [x, y] = range(e, 1 - axis);
        (from, to) = (from.max(x), to.min(y));
    }
    range(e, axis)
        .into_iter()
        .filter(|&at| lo < at && at < hi && from <= to)
        .map(|at| Side {
            axis,
            at,
            along: [from, to],
        })
        .collect()
}

/// Where on the plane the curves cross `side` of `s` inside the disc of `t`, one place for each
/// crossing (module docs); `own` is the reach within which a point is the end itself.
fn crossings(
    disc: &Disc,
    s: &Surface,
    side: &Side,
    t: &TouchEnd,
    own: f64,
) -> Option<Vec<[Ivl; 2]>> {
    let [from, to] = side.along;
    let knot = |i: u32| {
        if i == PARTS {
            to
        } else {
            from + (to - from) * (f64::from(i) / f64::from(PARTS))
        }
    };
    let mut left: Vec<(f64, f64, u32)> = (0..PARTS)
        .rev()
        .map(|i| (knot(i), knot(i + 1), HALVED))
        .collect();
    let mut found = Vec::new();
    // the last sign met with nothing off the disc since, and the run without one since then
    let mut last: Option<i32> = None;
    let mut run: Option<(i32, [Ivl; 2])> = None;
    while let Some((lo, hi, more)) = left.pop() {
        let read = piece(disc, s, side, (lo, hi), t, own)?;
        match (read, run) {
            (Read::Off, None) => last = None,
            (Read::Sign(now), None) => last = Some(now),
            (Read::Sign(now), Some((_, x))) => {
                if last? != now {
                    found.push(x);
                }
                (last, run) = (Some(now), None);
            }
            (Read::Way(way, x), None) if last.is_some() => run = Some((way, x)),
            (Read::Way(way, [p, q]), Some((before, [x, y]))) if way == before => {
                run = Some((way, [x.hull(p), y.hull(q)]));
            }
            // a crossing that may be on the disc's rim, at a side's end or where the side turns
            // along the curve, or a piece too long to tell
            _ => {
                let mid = lo + 0.5 * (hi - lo);
                if more == 0 || mid <= lo || mid >= hi {
                    return None;
                }
                left.extend([(mid, hi, more - 1), (lo, mid, more - 1)]);
            }
        }
    }
    run.is_none().then_some(found)
}

/// What `side` is over `lo..hi`; `None` where the surface has no enclosure there.
fn piece(
    disc: &Disc,
    s: &Surface,
    side: &Side,
    (lo, hi): (f64, f64),
    t: &TouchEnd,
    own: f64,
) -> Option<Read> {
    let j = s.jet1_over(side.part(lo, hi)?)?;
    let far = {
        let d = j.p - iv(Vec3::new(t.point.x, t.point.y, t.point.z));
        (d.x.square() + d.y.square() + d.z.square()).sqrt()
    };
    if far.lo > t.held || (own > 0.0 && far.hi <= own) {
        return Some(Read::Off);
    }
    let (x, _) = disc.place(&j);
    let (f, slope) = disc.over(x);
    if sign(f) != 0 {
        return Some(Read::Sign(sign(f)));
    }
    let along = if side.axis == 0 { j.sv } else { j.su };
    let [e1, e2, _] = disc.frame;
    let way = sign(dot(slope, [along.dot(e1), along.dot(e2)]));
    Some(if way != 0 && far.hi <= t.held {
        Read::Way(way, x)
    } else {
        Read::Long
    })
}

/// Whether the point of `s` over the places `x` is in its extent `e`: from the foot `uv` no
/// parameter goes faster over the plane than the box `chart` has it. `None` where a side of the extent
/// comes that near.
fn inside(
    disc: &Disc,
    s: &Surface,
    e: &Extent2d,
    chart: &Chart,
    uv: Point2,
    x: [Ivl; 2],
    res: f64,
) -> Option<bool> {
    let j = s.jet1_over(chart.over)?;
    let [e1, e2, _] = disc.frame;
    let (a11, a12, a21, a22) = (j.su.dot(e1), j.su.dot(e2), j.sv.dot(e1), j.sv.dot(e2));
    let det = a11 * a22 - a12 * a21;
    if sign(det) == 0 {
        return None;
    }
    let (from, _) = disc.place(&jet_at(s, uv)?);
    let d = [x[0] - from[0], x[1] - from[1]];
    let u = Ivl::from(uv.x) + (d[0] * a22 - d[1] * a21) / det;
    let v = Ivl::from(uv.y) + (d[1] * a11 - d[0] * a12) / det;
    let mut all = true;
    for (axis, at) in [(0, u), (1, v)] {
        if seam(s, e, axis, res) {
            continue;
        }
        let [lo, hi] = range(e, axis);
        if at.hi < lo || at.lo > hi {
            return Some(false);
        }
        all &= lo <= at.lo && at.hi <= hi;
    }
    all.then_some(true)
}
