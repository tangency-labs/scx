// Written for solidcorex. Apache-2.0.
//! An outline's arcs that follow each other and are one circle within the resolution, read as
//! arcs of one circle exactly ([`Region::arcs_within`]).
//!
//! A drawing's coordinates are rounded, so an arc drawn in pieces has centres and joints that are
//! out by a little. Walls drafted off such pieces are cones that all but touch: they cross far to
//! the side of the joint, or not at all. On one circle they are one cone in pieces.

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};

use super::{Halt, Region};
use crate::boolean::{RegionBooleanError, paid};
use crate::pinch::position;
use crate::segment::Segment;
use crate::tidy::sweep_of;

#[cfg(test)]
mod tests;

impl Region {
    /// The region with each run of arcs that follow each other, turn one way and lie within
    /// `zone` of one circle moved onto it, each arc a segment as before. That circle is about
    /// the centre of the arcs (the mean of theirs, each weighed by its length squared, if they
    /// differ), moved along the chord of the run to be as far from both its ends, and goes through
    /// these. A line that runs on into the run, and that the circle touches within `zone` of their
    /// joint, it touches exactly: the joint moves along the line to there. An arc alone is moved
    /// for such a line only, and not beside a pinch.
    ///
    /// The joints between two arcs of a run and those with such a line are all that move, each by
    /// at most `zone`; the [`pinches`](Region::pinches) stay. A loop that is one run has no ends,
    /// and its circle's radius is the mean of its joints' distances. A run stays as drawn where a
    /// joint would go further, or where rounding leaves open whether it would: one that is out by
    /// `zone` exactly stays.
    ///
    /// Arcs that are on one circle up to the rounding of their coordinates and `zone` squared over
    /// its radius stay as they are, if the lines it touches end where it does: a line drawn `zone`
    /// past its touching point ends half that square off the circle. So does a run that no such
    /// circle holds, whole: which of its arcs to leave out would depend on where it is begun. And
    /// so does the whole region where it would touch itself on those circles.
    ///
    /// # Errors
    ///
    /// [`RegionBooleanError::Stopped`] and [`RegionBooleanError::Exhausted`]: two units a segment,
    /// taken before any is read, and where arcs move what the check of the moved region asks.
    pub fn arcs_within(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, RegionBooleanError> {
        let loops = || core::iter::once(&self.outer).chain(&self.holes);
        let all: usize = loops().map(|l| l.segments.len()).sum();
        paid(all.saturating_mul(2), budget, stop)?;
        let mut read = self.clone();
        let mut moved = false;
        for l in core::iter::once(&mut read.outer).chain(read.holes.iter_mut()) {
            moved |= on_one_circle(&mut l.segments, &self.pinches, zone, &mut || {
                paid(0, budget, stop)
            })?;
        }
        if !moved {
            return Ok(read);
        }
        let holes = read.holes.iter().map(|h| h.segments.clone()).collect();
        let pinched = !self.pinches.is_empty();
        let checked = Self::paid(
            read.outer.segments.clone(),
            holes,
            self.resolution,
            pinched,
            &mut |units| paid(usize::try_from(units).unwrap_or(usize::MAX), budget, stop),
        );
        match checked {
            Ok(_) => Ok(read),
            Err(Halt::Refused(_)) => Ok(self.clone()),
            Err(Halt::Ended(why)) => Err(why),
        }
    }
}

/// An arc as it is read here, about its centre with the mean of its ends' distances.
#[derive(Clone, Copy)]
struct Arc {
    centre: Point2,
    radius: f64,
    ends: [Point2; 2],
    sense: Sense,
}

impl Arc {
    fn of(s: &Segment) -> Option<Self> {
        let Segment::Arc {
            centre,
            start,
            end,
            sense,
        } = *s
        else {
            return None;
        };
        let radius = 0.5 * ((start - centre).length() + (end - centre).length());
        Some(Self {
            centre,
            radius,
            ends: [start, end],
            sense,
        })
    }

    fn sweep(&self) -> f64 {
        sweep_of(self.centre, self.ends[0], self.ends[1], self.sense)
    }

    /// The way it runs at its point `p`, as long as its radius.
    fn heading(&self, p: Point2) -> Vec2 {
        let v = p - self.centre;
        match self.sense {
            Sense::Forward => Vec2::new(-v.y, v.x),
            Sense::Reversed => Vec2::new(v.y, -v.x),
        }
    }

    /// How far its points are from the circle of `radius` about `centre`, at most. Their
    /// distance from `centre` is greatest and least at its ends, or on the line of the two
    /// centres where the arc crosses it. Just inside an end it runs at its mean radius, which is
    /// not where the end itself is if the two ends are not as far from its centre: both count.
    fn off(&self, centre: Point2, radius: f64) -> f64 {
        let ends = self.ends.map(|p| ((p - centre).length() - radius).abs());
        let apart = self.centre - centre;
        let d = apart.length();
        let mut off = ends[0].max(ends[1]);
        for p in self.ends {
            let v = p - self.centre;
            let inside = apart + v * (self.radius / v.length());
            off = off.max((inside.length() - radius).abs());
        }
        if d > 0.0 {
            for side in [1.0, -1.0] {
                let p = self.centre + apart * (side * self.radius / d);
                if sweep_of(self.centre, self.ends[0], p, self.sense) <= self.sweep() {
                    off = off.max(((self.radius + side * d).abs() - radius).abs());
                }
            }
        }
        off
    }

    /// What the rounding of its coordinates can make of a distance to it.
    fn rounding(&self) -> f64 {
        let far = [self.centre, self.ends[0], self.ends[1]]
            .iter()
            .fold(self.radius, |m, p| m.max(p.x.abs()).max(p.y.abs()));
        8.0 * f64::EPSILON * far
    }

    /// Whether its points are within `zone` of the circle of `radius` about `centre`, whatever the
    /// rounding in [`off`](Self::off). That is of lengths about the centres only, so it doesn't
    /// grow with the distance from the origin.
    fn within(&self, centre: Point2, radius: f64, zone: f64) -> bool {
        self.off(centre, radius) + 8.0 * f64::EPSILON * (self.radius + radius) <= zone
    }

    /// Whether the two can be within `zone` of one circle: each is then within twice that of the
    /// other's.
    fn beside(&self, next: &Self, zone: f64) -> bool {
        let most = 2.0 * zone + self.rounding().max(next.rounding());
        self.sense == next.sense
            && self.off(next.centre, next.radius) <= most
            && next.off(self.centre, self.radius) <= most
    }
}

/// Moves the runs of arcs of the loop `segs` onto their circles ([`Region::arcs_within`]);
/// whether any moved. `ask` is asked at each segment of each pass.
fn on_one_circle(
    segs: &mut [Segment],
    pinches: &[Point2],
    zone: f64,
    ask: &mut impl FnMut() -> Result<(), RegionBooleanError>,
) -> Result<bool, RegionBooleanError> {
    let n = segs.len();
    if n < 2 {
        return Ok(false);
    }
    let mut arcs = Vec::with_capacity(n);
    for s in segs.iter() {
        ask()?;
        arcs.push(Arc::of(s));
    }
    // whether each segment goes on from the one before
    let mut goes_on = Vec::with_capacity(n);
    for (i, next) in arcs.iter().enumerate() {
        ask()?;
        let before = arcs.get((i + n - 1) % n).copied().flatten();
        goes_on.push(match (before, next) {
            (Some(a), Some(b)) => position(pinches, b.ends[0]).is_none() && a.beside(b, zone),
            _ => false,
        });
    }
    let first = goes_on.iter().position(|on| !on);
    let mut moved = false;
    let mut run: Vec<(usize, Arc)> = Vec::new();
    let order = (0..n).map(|k| (first.unwrap_or(0) + k) % n);
    for i in order {
        ask()?;
        if !goes_on.get(i).copied().unwrap_or(false) {
            moved |= settle(segs, &run, false, pinches, zone);
            run.clear();
        }
        if let Some(Some(a)) = arcs.get(i) {
            run.push((i, *a));
        }
    }
    Ok(moved | settle(segs, &run, first.is_none(), pinches, zone))
}

/// Moves `run`, a whole `ring` or between two ends, onto its circle; whether it did. An arc
/// alone moves only to touch a line beside it, and with no pinch at its ends.
fn settle(
    segs: &mut [Segment],
    run: &[(usize, Arc)],
    ring: bool,
    pinches: &[Point2],
    zone: f64,
) -> bool {
    let (Some((i, head)), Some((j, last))) = (run.first(), run.last()) else {
        return false;
    };
    let n = segs.len();
    let rounding = run.iter().fold(0.0_f64, |m, (_, a)| m.max(a.rounding()));
    let ends = [head.ends[0], last.ends[1]];
    let (c, r) = circle(run, ends, ring, rounding);
    // the lines beside the run that touch its circle
    let beside = [(i + n - 1) % n, (j + 1) % n];
    let touched = if ring {
        [None; 2]
    } else {
        let side = |k: usize, p: Point2, run_on: Vec2| {
            Side::of(segs.get(k)?, p)
                .filter(|s| position(pinches, p).is_none() && s.touches(c, p, run_on, zone))
        };
        [
            side(beside[0], ends[0], head.heading(ends[0])),
            side(beside[1], ends[1], last.heading(ends[1])),
        ]
    };
    // alone beside a pinch it may be half of a round that the pinch parts
    let alone = run.len() < 2;
    if alone
        && (touched.iter().all(Option::is_none)
            || ends.iter().any(|p| position(pinches, *p).is_some()))
    {
        return false;
    }
    let exact = [(touched[0], ends[0]), (touched[1], ends[1])]
        .iter()
        .all(|(s, p)| s.is_none_or(|s| (s.foot(c) - *p).length() <= s.rounding(r, rounding)));
    // a line drawn `zone` past where it touches ends half of this square off the circle
    let slight = rounding + zone * zone / r;
    let on = |p: Point2| ((p - c).length() - r).abs() <= slight;
    let as_drawn = |a: &Arc| (a.centre - c).length() <= slight && a.ends.iter().all(|p| on(*p));
    if exact && run.iter().all(|(_, a)| as_drawn(a)) {
        return false;
    }
    let on_it = |c: Point2, r: f64, ends: [Point2; 2]| {
        let at = joints(run, (!ring).then_some(ends), c, r, zone)?;
        Some((c, ends, at))
    };
    let Some((c, ends, at)) = touching(touched, ends, c)
        .and_then(|(c, r, at)| on_it(c, r, at))
        .or_else(|| on_it(c, r, ends))
    else {
        return false;
    };
    for ((i, a), [start, end]) in run.iter().zip(at) {
        if let Some(s) = segs.get_mut(*i) {
            *s = Segment::arc(c, start, end, a.sense);
        }
    }
    if touched[0].is_some()
        && let Some(Segment::Line { end, .. }) = segs.get_mut(beside[0])
    {
        *end = ends[0];
    }
    if touched[1].is_some()
        && let Some(Segment::Line { start, .. }) = segs.get_mut(beside[1])
    {
        *start = ends[1];
    }
    true
}

/// Whether `p` is within `zone` of `q`, whatever the last digits of the two are: what is out by
/// `zone` exactly is not, in any place.
fn near(p: Point2, q: Point2, zone: f64) -> bool {
    let far = [p.x, p.y, q.x, q.y, zone]
        .iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    (p - q).length() + 2.0 * f64::EPSILON * far <= zone
}

/// The ends of each arc of `run` as they are written on the circle of `r` about `c`, the run's
/// own at `ends` unless it is a ring. `None` where an arc is not within `zone` of that circle or
/// one of these points not within `zone` of the drawn one, or rounding leaves that open.
fn joints(
    run: &[(usize, Arc)],
    ends: Option<[Point2; 2]>,
    c: Point2,
    r: f64,
    zone: f64,
) -> Option<Vec<[Point2; 2]>> {
    let onto = |p: Point2| {
        let v = p - c;
        c + v * (r / v.length())
    };
    let mut at: Vec<[Point2; 2]> = run.iter().map(|(_, a)| a.ends.map(onto)).collect();
    if let Some([p, q]) = ends {
        at.first_mut()?[0] = p;
        at.last_mut()?[1] = q;
    }
    let holds = r > zone
        && run.iter().zip(&at).all(|((_, a), [p, q])| {
            a.within(c, r, zone) && near(*p, a.ends[0], zone) && near(*q, a.ends[1], zone)
        });
    holds.then_some(at)
}

/// A line beside a run of arcs, by its joint with it.
#[derive(Clone, Copy)]
struct Side {
    at: Point2,
    along: Vec2,
    long: f64,
}

impl Side {
    fn of(s: &Segment, at: Point2) -> Option<Self> {
        let Segment::Line { start, end } = *s else {
            return None;
        };
        let (long, along) = (end - start).length_and_unit()?;
        Some(Self {
            at,
            along: along.as_vec(),
            long,
        })
    }

    /// The line's point nearest to `c`.
    fn foot(&self, c: Point2) -> Point2 {
        self.at + self.along * (c - self.at).dot(self.along)
    }

    /// The unit normal towards `c`.
    fn towards(&self, c: Point2) -> Vec2 {
        let n = Vec2::new(-self.along.y, self.along.x);
        if (c - self.at).dot(n) < 0.0 {
            n * -1.0
        } else {
            n
        }
    }

    /// Whether it runs on into an arc about `c` that heads `run_on` at the joint `p`, as the
    /// circle touches the line within `zone` of there.
    fn touches(&self, c: Point2, p: Point2, run_on: Vec2, zone: f64) -> bool {
        self.along.dot(run_on) > 0.0 && near(self.foot(c), p, zone)
    }

    /// What the rounding of the coordinates can move the foot of the centre of a circle of `r` by.
    fn rounding(&self, r: f64, rounding: f64) -> f64 {
        rounding * (1.0 + r / self.long)
    }
}

/// The circle that touches the lines given of `sides`, one at least, and goes through the one of
/// `ends` that has none, with where it does. It touches the first line where that is nearest to
/// `c`, which is on the circle's side of both.
fn touching(
    sides: [Option<Side>; 2],
    ends: [Point2; 2],
    c: Point2,
) -> Option<(Point2, f64, [Point2; 2])> {
    let from = |s: Side| (s.foot(c), s.towards(c));
    // about `f + n r`, and as far as `r` from the other end
    let through = |f: Point2, n: Vec2, q: Point2| {
        let to = q - f;
        to.dot(to) / (2.0 * n.dot(to))
    };
    let (c, r, at) = match sides {
        [None, None] => return None,
        [Some(s), None] => {
            let (f, n) = from(s);
            let r = through(f, n, ends[1]);
            (f + n * r, r, [f, ends[1]])
        }
        [None, Some(s)] => {
            let (f, n) = from(s);
            let r = through(f, n, ends[0]);
            (f + n * r, r, [ends[0], f])
        }
        [Some(s), Some(t)] => {
            let ((f, n), m) = (from(s), t.towards(c));
            let r = (f - t.at).dot(m) / (1.0 - n.dot(m));
            let c = f + n * r;
            (c, r, [f, t.foot(c)])
        }
    };
    // false for what is no number too
    (r > 0.0 && c.x.is_finite() && c.y.is_finite() && r.is_finite()).then_some((c, r, at))
}

/// The circle [`Region::arcs_within`] moves `run` onto, whose ends are `ends` unless it is a
/// `ring`.
fn circle(run: &[(usize, Arc)], ends: [Point2; 2], ring: bool, rounding: f64) -> (Point2, f64) {
    let about = run.first().map_or(ends[0], |(_, a)| a.centre);
    // from the first centre, so equal ones give it back as it is
    let (mut sum, mut by) = (0.0, Vec2::new(0.0, 0.0));
    for (_, a) in run {
        let long = a.radius * a.sweep();
        sum += long * long;
        by += (a.centre - about) * (long * long);
    }
    let c = if sum > 0.0 {
        about + by * (1.0 / sum)
    } else {
        about
    };
    if ring {
        let all: f64 = run.iter().map(|(_, a)| (a.ends[1] - c).length()).sum();
        return (c, all / run.len() as f64);
    }
    let [p, q] = ends;
    let far = |c: Point2| [(p - c).length(), (q - c).length()];
    let (chord, [a, b]) = (q - p, far(c));
    let long = chord.length();
    if (a - b).abs() <= rounding || long <= rounding {
        return (c, 0.5 * (a + b));
    }
    let along = chord * (1.0 / long);
    let middle = p + chord * 0.5;
    let c = c + along * (middle - c).dot(along);
    let [a, b] = far(c);
    (c, 0.5 * (a + b))
}
