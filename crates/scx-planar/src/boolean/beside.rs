// Written for solidcorex. Apache-2.0.
//! Where a chorded curve of one operand runs beside a line, an arc or a circle of the other
//! part way along both: a hole's spline section touching the side of a sheet's flat, say.
//!
//! The arrangement draws a cubic as chords, and a chord lies off its curve by its sag, which
//! grows with the cubic. Between two chord ends a touch is out of its sight: the curve reaches
//! the other's side there and the chord does not, or the curve dips past it and the chord stays
//! short, or crosses it far from where the curve does. So the curve is cut where its gap to the
//! side is stationary too ([`crate::touch_split::beside`]):
//!
//! - Proved nearer the side than the resolution ([`shallow`]), the two touch there, and the chords
//!   meet at the side's own point: one vertex of both, whatever is asked of it later.
//! - Farther off, the chords meet at the curve's own point. The side is cut below it as well: a
//!   dip's chords leave the side within the resolution at both of its ends, so a stretch of the
//!   side that spans the dip can have its ends and its middle all within the resolution of the
//!   curve, and no point test says which side of the curve it is on; the point below the deepest
//!   one is clear of it. The side's two pieces are one again in the answer, where nothing else
//!   meets them.
//! - Between such a point, or an end of the curve beside the side, and the next one on the other
//!   side of it, the curve crosses the side; it is cut there, at the side's point.
//! - An even cut within the resolution of the side, but not at the meeting, is left out: its vertex
//!   would glue the side to the curve and move the meeting there (as [`super::below_lines`] leaves
//!   such cuts out).

use scx_algo::box_tree::BoxTree;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;

use super::{
    Atom, Cut, Cuts, Pay, RegionBooleanError, chorded, dist, even_cuts, lies_on, paid, stored,
};
use crate::contact::{Shape, point_clear};
use crate::profiles::{at, chords};
use crate::region::{Loop, Region};
use crate::segment::Segment;
use scx_num::vector2d::Point2;

/// The most stretches of a curve looked at beside one other curve. A touch is bracketed in some
/// tens; a curve that lies along the other keeps being halved, and has no one point to cut at.
const MOST: usize = 256;

/// What looking at one stationary point costs: the most stretches [`shallow`] reads about it.
const LOW: usize = 16;

/// The segments of `rs`, in the order the chorded operands number them.
fn segments<'r>(rs: &'r [&Region]) -> impl Iterator<Item = &'r Segment> {
    rs.iter()
        .flat_map(|r| core::iter::once(r.outer()).chain(r.holes()))
        .flat_map(Loop::segments)
}

/// The cuts beside the other operand's sides, for both operands.
#[derive(Default)]
pub(super) struct Beside {
    /// For each operand segment, by its number, how its cuts change beside a side; not at all for
    /// a segment that is not chorded.
    pub(super) cuts: Vec<Change>,
    /// The points of sides below a curve's point farther from them than the resolution, each with
    /// the number of the side's segment.
    feet: Vec<(u32, Point2)>,
}

/// How the cuts of a chorded curve change beside the other operand's sides.
#[derive(Default)]
pub(super) struct Change {
    /// The cuts added.
    pub(super) more: Vec<Cut>,
    /// The numbers of the even cuts left out, ascending.
    pub(super) less: Vec<usize>,
}

impl Beside {
    pub(super) fn of(
        a: &[&Region],
        b: &[&Region],
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, RegionBooleanError> {
        let mut out = Self::default();
        let (of_a, count) = sides(a, 0, budget, stop)?;
        let (of_b, _) = sides(b, count, budget, stop)?;
        cuts(a, &of_b, res, &mut out, budget, stop)?;
        cuts(b, &of_a, res, &mut out, budget, stop)?;
        Ok(out)
    }

    /// Adds the feet to `into`, the cuts of `atoms` (which run by their segments' numbers).
    pub(super) fn cut_sides(
        &self,
        atoms: &[Atom],
        zone: f64,
        into: &mut Cuts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), RegionBooleanError> {
        for &(source, foot) in &self.feet {
            let from = atoms.partition_point(|a| a.src < source);
            for (i, atom) in atoms
                .iter()
                .enumerate()
                .skip(from)
                .take_while(|(_, a)| a.src == source)
            {
                paid(1, budget, stop)?;
                if lies_on(atom, foot, zone) {
                    into.at.entry(i).or_default().push(foot);
                }
            }
        }
        Ok(())
    }
}

/// A line, an arc or a circle of an operand, its box and its segment's number.
type Side<'r> = (&'r Segment, Extent2d, u32);

/// The sides of `rs`, whose segments are numbered from `first`, and the number after the last.
/// Each segment is paid for before it is read.
fn sides<'r>(
    rs: &'r [&Region],
    first: u32,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Side<'r>>, u32), RegionBooleanError> {
    let mut out = Vec::new();
    let mut number = first;
    for s in segments(rs) {
        paid(1, budget, stop)?;
        if matches!(
            s,
            Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. }
        ) && let Some(b) = s.bounds()
        {
            out.push((s, b, number));
        }
        number += 1;
    }
    Ok((out, number))
}

/// For each segment of `rs`, its cuts beside the `sides` of the other operand; none for a
/// segment that is not chorded. Each segment, each pair whose boxes come near and each stretch
/// looked at is a unit of `budget`, paid before it is read ([`MOST`] stretches at once), and `stop`
/// is asked at each payment.
///
/// A curve with an end of the other on it (within [`Resolution::xsect`]) is left as it is: the
/// two may be one curve drawn twice, and that end is a cut already ([`super::chord_cuts`]).
///
/// # Errors
///
/// [`RegionBooleanError::Exhausted`] and [`RegionBooleanError::Stopped`].
fn cuts(
    rs: &[&Region],
    sides: &[Side<'_>],
    res: Resolution,
    out: &mut Beside,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), RegionBooleanError> {
    let zone = res.zone().mm();
    let mut pay = |units: usize| paid(units, budget, stop);
    // A sort at each level of the tree.
    pay(sides.len() * (sides.len().max(1).ilog2() as usize + 1))?;
    let tree = BoxTree::new(&sides.iter().map(|&(_, b, _)| b).collect::<Vec<_>>());
    for seg in segments(rs) {
        pay(1)?;
        let mut change = Change::default();
        if chorded(seg)
            && !sides.is_empty()
            && let Some(b) = seg.bounds()
        {
            let n = chords(seg);
            pay(n)?;
            let reach = zone + sag(seg, n);
            for k in tree.overlapping(&b, reach) {
                let Some(&(o, _, number)) = sides.get(k) else {
                    continue;
                };
                pay(MOST + 4 * n)?;
                if !clear_ends(seg, o, (zone, res.xsect().mm())) {
                    continue;
                }
                for c in near_side(seg, o, n, (zone, reach), &mut pay)? {
                    match c {
                        Near::On(t, foot) => change.more.push((t, foot)),
                        Near::Glued(i) => change.less.push(i),
                        Near::Below(foot) => out.feet.push((number, foot)),
                        Near::Off(t, p, foot) => {
                            change.more.push((t, p));
                            out.feet.push((number, foot));
                        }
                    }
                }
            }
        }
        pay(2 * change.less.len())?;
        change.less.sort_unstable();
        change.less.dedup();
        out.cuts.push(change);
    }
    Ok(())
}

/// Where a curve runs beside a side of the other operand, by the curve's parameter.
enum Near {
    /// It meets the side here, at this point of the side: a crossing, or a touch.
    On(f64, Point2),
    /// Its gap to the side is stationary and not proved thinner than the resolution: its own
    /// point, and the side's below it.
    Off(f64, Point2, Point2),
    /// The side's point below an end of the curve that is farther from it than the resolution.
    Below(Point2),
    /// The even cut of this number is no cut of the curve here.
    Glued(usize),
}

/// What two points about `p` apart by `q - p`, and that distance, are rounded by.
fn rounding(p: Point2, q: Point2) -> f64 {
    gamma(16) * (p.x.abs() + p.y.abs() + dist(p, q))
}

/// What the gap of `p` to `o` can be off by as its coordinates and `o`'s are stored ([`stored`]).
fn gap_stored(o: &Segment, p: Point2) -> f64 {
    let (across, r) = match *o {
        Segment::Line { start, end } => ((end - start).perp(), 0.0),
        Segment::Arc { centre, start, .. } => (p - centre, dist(centre, start)),
        Segment::Circle { centre, radius, .. } => (p - centre, radius),
        _ => return f64::INFINITY,
    };
    stored(across, &[p, o.start(), o.end()], r)
}

/// Whether the curve's stationary point at `t` is a touch: its gap to the side is proved thinner
/// than the resolution, whatever the coordinates were rounded by. Exactly the resolution stays a
/// gap, or a dip with two crossings, and so does one that rounding leaves open: the curve is read
/// as it is stored then, and the arrangement builds that or says it can't be told.
fn shallow(seg: &Segment, o: &Segment, t: f64, zone: f64) -> bool {
    crate::touch_split::most_gap(seg, o, t)
        .is_some_and(|gap| gap + gap_stored(o, at(seg, t)) < zone)
}

/// What a [`Sample`] is.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    /// The even cut of this number.
    Even(usize),
    /// A stationary point of the gap.
    Low,
    /// A vertex: an end of the curve, or this end of the side, which lies on the curve.
    Vertex(Option<Point2>),
}

/// A point of the curve looked at beside a side.
#[derive(Clone, Copy)]
struct Sample {
    t: f64,
    p: Point2,
    gap: f64,
    kind: Kind,
    /// Whether it lies on the side, at the resolution.
    on: bool,
}

/// How `seg`, in `n` even chords, runs beside `o`: the cuts it takes and the even cuts it drops.
///
/// The curve is read at its ends, its even cuts, the stationary points of its gap to `o` within
/// `reach`, and the ends of `o` that lie on it. Between two of these in a row that are not on the
/// side the gap rises or falls all the way. A run of them that are on the side is ONE meeting,
/// however long: a flat curve has many even cuts within the resolution of the side, and each
/// would glue the side to it.
///
/// - A run that holds one vertex meets there. One that holds two or more is a stretch the two
///   curves share, and is left as it is.
/// - Else, where the curve leaves on the other side than it came from, it crosses once.
/// - Else it touches at its stationary point.
///
/// The two walks are linear in the samples, which the caller has paid for; each stationary point
/// is paid for here before it is read.
///
/// # Errors
///
/// `pay`'s, and [`RegionBooleanError::Undecided`] where a run without a vertex holds two stationary points
/// apart: that may be one meeting or several.
fn near_side(
    seg: &Segment,
    o: &Segment,
    n: usize,
    (zone, reach): (f64, f64),
    pay: &mut Pay<'_>,
) -> Result<Vec<Near>, RegionBooleanError> {
    let foot = |p: Point2| {
        let q = o.closest_param(p).map(|u| at(o, u))?;
        ((dist(p, q) - gap(o, p).abs()).abs() <= rounding(p, q)).then_some(q)
    };
    let sample = |t: f64, kind: Kind| {
        let p = at(seg, t);
        let gap = gap(o, p);
        let on = match kind {
            Kind::Low => shallow(seg, o, t, zone),
            Kind::Vertex(_) => {
                gap.abs() <= zone + rounding(p, p) && !point_clear(p, &Shape::new(o), zone)
            }
            Kind::Even(_) => gap.abs() <= zone + rounding(p, p),
        } && foot(p).is_some();
        Sample {
            t,
            p,
            gap,
            kind,
            on,
        }
    };
    let mut out = Vec::new();
    let mut all = vec![
        sample(0.0, Kind::Vertex(None)),
        sample(1.0, Kind::Vertex(None)),
    ];
    let lows = crate::touch_split::beside(seg, o, reach, &mut { MOST });
    pay(LOW * lows.len())?;
    let lows: Vec<Sample> = lows
        .into_iter()
        .map(|t| sample(t, Kind::Low))
        // An end of the curve stands for a stationary point at it.
        .filter(|s| {
            s.gap.abs() <= reach
                && dist(s.p, seg.start()) > zone
                && dist(s.p, seg.end()) > zone
        })
        .collect();
    for i in 1..n {
        let e = sample(i as f64 / n as f64, Kind::Even(i));
        // The stationary point stands for an even cut at it.
        let k = lows.partition_point(|l| l.t < e.t);
        if [k.checked_sub(1), Some(k)]
            .into_iter()
            .flatten()
            .filter_map(|k| lows.get(k))
            .any(|l| dist(l.p, e.p) <= rounding(l.p, e.p))
        {
            out.push(Near::Glued(i));
        } else {
            all.push(e);
        }
    }
    if !matches!(o, Segment::Circle { .. }) {
        for e in [o.start(), o.end()] {
            if let Some(t) = seg.closest_param(e)
                && dist(at(seg, t), e) <= zone
            {
                all.push(Sample {
                    on: true,
                    ..sample(t, Kind::Vertex(Some(e)))
                });
            }
        }
    }
    all.extend(&lows);
    all.sort_by(|a, b| a.t.total_cmp(&b.t));
    let knot = |s: &Sample| !matches!(s.kind, Kind::Even(_));
    let close = |s: Option<Sample>| s.is_some_and(|s| s.gap.abs() <= reach);
    // After each sample, the next stationary point or end, and the next sample off the side.
    let mut after = vec![(None, None); all.len()];
    let mut next = (None, None);
    for (slot, s) in after.iter_mut().zip(&all).rev() {
        *slot = next;
        if knot(s) {
            next.0 = Some(*s);
        }
        if !s.on {
            next.1 = Some(*s);
        }
    }
    let after = |i: usize| after.get(i).copied().unwrap_or_default();
    let mut i = 0;
    // The last of each before the sample looked at.
    let (mut before, mut off) = (None, None);
    while let Some(&s) = all.get(i) {
        if !s.on {
            if knot(&s) {
                before = Some(s);
            }
            // Between two points off the side a crossing is cut where a stationary point or an
            // end beside it makes the chord there miss it.
            if let Some(&t) = all.get(i + 1)
                && !t.on
                && (s.gap < 0.0) != (t.gap < 0.0)
                && (close(before) || close(after(i).0))
            {
                cross(seg, o, (s, t), &foot, &mut out);
            }
            if knot(&s)
                && s.gap.abs() <= reach
                && let Some(q) = foot(s.p)
            {
                let least = least_clear(&s, q, [off, after(i).1], zone);
                out.push(match s.kind {
                    Kind::Low if s.gap.abs() >= zone - rounding(s.p, q) => {
                        Near::Off(s.t, moved_off(q, s.p, least), q)
                    }
                    Kind::Low => Near::Off(s.t, s.p, q),
                    // The end is another curve's too, so the side's point moves.
                    _ => Near::Below(moved_off(s.p, q, least)),
                });
            }
            off = Some(s);
            i += 1;
            continue;
        }
        let run: Vec<Sample> = all.iter().skip(i).take_while(|s| s.on).copied().collect();
        let (from, to) = (
            i.checked_sub(1).and_then(|k| all.get(k)),
            all.get(i + run.len()),
        );
        let last = before;
        before = run.iter().rfind(|s| knot(s)).copied().or(before);
        i += run.len();
        let of = |vertex: bool| -> Vec<Sample> {
            let mut one: Vec<Sample> = Vec::new();
            for s in run
                .iter()
                .filter(|s| knot(s) && matches!(s.kind, Kind::Vertex(_)) == vertex)
            {
                if one.last().is_none_or(|l| dist(l.p, s.p) > zone) {
                    one.push(*s);
                }
            }
            one
        };
        let (vertices, lows) = (of(true), of(false));
        if vertices.len() > 1 {
            continue;
        }
        // An end of the curve past the side by the resolution, to rounding: whether the curve
        // crosses twice there or touches can't be told.
        if let Some(v) = vertices.first()
            && v.gap.abs() + gap_stored(o, v.p) >= zone
            && [from, to]
                .into_iter()
                .flatten()
                .any(|s| (s.gap < 0.0) != (v.gap < 0.0))
        {
            return Err(RegionBooleanError::Undecided);
        }
        // The side ends beside a dip deeper than the resolution, at a point where the curve is
        // back within it: the curve may cross there or past it, on what the side goes on as. No
        // cut is changed then; the arrangement builds the two as they are, or can't tell.
        let next = after(i - 1).0;
        if vertices
            .iter()
            .any(|v| matches!(v.kind, Kind::Vertex(Some(_))))
            && [last, next]
                .into_iter()
                .flatten()
                .any(|s| !s.on && s.gap.abs() <= reach)
        {
            return Ok(Vec::new());
        }
        if vertices.is_empty() {
            if lows.len() > 1 {
                return Err(RegionBooleanError::Undecided);
            }
            if let (Some(&s), Some(&t)) = (from, to)
                && (s.gap < 0.0) != (t.gap < 0.0)
            {
                cross(seg, o, (s, t), &foot, &mut out);
            } else if let Some(low) = lows.first()
                && let Some(q) = foot(low.p)
            {
                out.push(Near::On(low.t, q));
            }
        }
        out.extend(run.iter().filter_map(|s| match s.kind {
            Kind::Even(i) => Some(Near::Glued(i)),
            // The chords meet at the side's end itself.
            Kind::Vertex(Some(e)) => Some(Near::On(s.t, e)),
            _ => None,
        }));
    }
    Ok(out)
}

/// How far apart the curve's vertex `s` and its `foot` on the side have to be for the foot to be
/// no nearer than the `zone` to either chord at `s`. A chord to the next point `beside` it slopes,
/// so it passes the foot a little nearer than the curve does: a gap or a dip of exactly the
/// resolution would be told from none by the point and not by the chords. (A thousandth of the
/// zone covers a slope of 0.03, and makes the two curves at a joint ask for the same.)
fn least_clear(s: &Sample, foot: Point2, beside: [Option<Sample>; 2], zone: f64) -> f64 {
    let slope = beside
        .into_iter()
        .flatten()
        .map(|b| (b.gap - s.gap).abs() / dist(b.p, s.p))
        .fold(0.0, f64::max);
    zone * (1.0 + (slope * slope).max(1e-3)) + 2.0 * rounding(s.p, foot)
}

/// `p`, moved straight away from `from` to be `least` from it where it is nearer.
fn moved_off(from: Point2, p: Point2, least: f64) -> Point2 {
    let off = dist(from, p);
    if off >= least || off <= 0.0 {
        return p;
    }
    from + (p - from) * (least / off)
}

/// Adds the crossing of `seg` and `o` between the samples `s` and `t`, on two sides of `o`.
fn cross(
    seg: &Segment,
    o: &Segment,
    (s, t): (Sample, Sample),
    foot: &impl Fn(Point2) -> Option<Point2>,
    out: &mut Vec<Near>,
) {
    let x = root(|u| gap(o, at(seg, u)), s.t, t.t, s.gap);
    if let Some(q) = foot(at(seg, x)) {
        out.push(Near::On(x, q));
    }
}

/// The signed gap of `p` to the line or circle that `o` is a piece of.
fn gap(o: &Segment, p: Point2) -> f64 {
    match *o {
        Segment::Line { start, end } => {
            let d = end - start;
            let v = p - start;
            (d.x * v.y - d.y * v.x) / dist(start, end)
        }
        Segment::Arc { centre, start, .. } => dist(centre, p) - dist(centre, start),
        Segment::Circle { centre, radius, .. } => dist(centre, p) - radius,
        _ => f64::INFINITY,
    }
}

/// Where `f` changes sign between `a` and `b`, `f(a)` being `fa`, halved down to the float.
fn root(f: impl Fn(f64) -> f64, mut a: f64, mut b: f64, fa: f64) -> f64 {
    loop {
        let m = a + 0.5 * (b - a);
        if m <= a || m >= b {
            return m;
        }
        if (f(m) < 0.0) == (fa < 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
}

/// Twice the most the `n` even chords of `seg` lie off it at their middles.
fn sag(seg: &Segment, n: usize) -> f64 {
    let even = even_cuts(seg, n);
    even.iter()
        .zip(even.iter().skip(1))
        .filter(|((_, p), (_, q))| p != q)
        .map(|(&(s, p), &(t, q))| gap(&Segment::line(p, q), at(seg, 0.5 * (s + t))).abs())
        .fold(0.0, f64::max)
        * 2.0
}

/// Whether no end of `o` lies past the `zone` of `seg` but within the `overlap` of it, where the
/// two may be one curve drawn twice ([`super::one_curve`]); a whole circle has no ends.
fn clear_ends(seg: &Segment, o: &Segment, (zone, overlap): (f64, f64)) -> bool {
    matches!(o, Segment::Circle { .. })
        || [o.start(), o.end()].into_iter().all(|e| {
            seg.closest_param(e).is_some_and(|t| {
                let d = dist(at(seg, t), e);
                d <= zone || d > overlap
            })
        })
}
