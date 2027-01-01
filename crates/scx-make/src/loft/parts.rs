// Written for solidcorex. Apache-2.0.

//! Sections drawn in parts (issue 1497): a loft goes through the curves of its sections, and a line
//! or an arc drawn as two, or a circle as four, is the one curve all the same.
//!
//! [`Kept::read_by`] puts the parts together before the sections are matched, so that the skin is
//! the one of the curves drawn whole. The parts keep the faces they had: [`Joints`] cuts the skin
//! where each vertex between two parts is, along its line of constant parameter, and the shape does
//! not change.

use std::borrow::Cow;
use std::sync::Arc;

use core::f64::consts::TAU;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::fmath;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_planar::Segment;

use super::connect::SectionPoint;
use super::error::{LoftDefect, LoftError};
use super::guide::CORNER;
use super::points::side;
use super::section::{Kept, MIN_SWEEP, Piece, Placed, Section, nearest, pieces_in, stations};
use super::stack::{A_DERIVATIVE, Meter};

/// Arcs of one circle that turn this near once round it (radians) close it: far more than the
/// roundings of their angles, far less than any arc.
pub(super) const FULL_TURN: f64 = 1e-9;

/// Pays for a segment about to be read, and hears the stop.
pub(super) type Pay<'p> = dyn FnMut() -> Result<(), LoftError> + 'p;

/// A section as a loft reads it by [`LoftRules::whole_curves`](super::LoftRules::whole_curves), each run of its segments along one
/// curve a single segment ([`Kept::on_whole_curves`]).
pub(super) struct Whole<'a> {
    pub(super) section: Cow<'a, Section>,
    /// For each of its segments, those of the [`Kept`] section it runs over, in order, and the
    /// fraction of its sweep each starts at. Empty where every segment is as kept.
    runs: Vec<Vec<(usize, f64)>>,
    /// The vertices inside them, but for those the section says its curve goes on through
    /// ([`Section::with_joins`]).
    joints: Vec<Point2>,
}

/// A section on the whole curves it runs along, for the loft that matched it.
pub(super) struct Drawn {
    pub(super) section: Section,
    /// Where it was drawn in parts, in its frame's coordinates.
    joints: Vec<Point2>,
}

/// The sections on their whole curves, `None` where none was drawn in parts.
pub(super) fn drawn(whole: Vec<Whole<'_>>) -> Option<Vec<Drawn>> {
    let one = |w: Whole<'_>| Drawn {
        section: w.section.into_owned(),
        joints: w.joints,
    };
    let parts = whole.iter().any(|w| !w.runs.is_empty());
    parts.then(|| whole.into_iter().map(one).collect())
}

impl Whole<'_> {
    /// The kept segment that segment `i` is, or starts on.
    pub(super) fn kept(&self, i: usize) -> usize {
        let first = self.runs.get(i).and_then(|r| r.first());
        first.map_or(i, |&(k, _)| k)
    }

    /// The last kept segment that segment `i` runs over.
    pub(super) fn last_kept(&self, i: usize) -> usize {
        let last = self.runs.get(i).and_then(|r| r.last());
        last.map_or(i, |&(k, _)| k)
    }

    /// The place `p`, on a segment of the kept section, on this one's. One off its segment, a
    /// fraction not in `[0, 1]`, stays as it is, for the match to refuse.
    pub(super) fn place(&self, p: SectionPoint) -> SectionPoint {
        if !(0.0..=1.0).contains(&p.fraction) {
            return p;
        }
        for (segment, run) in self.runs.iter().enumerate() {
            let Some(at) = run.iter().position(|&(k, _)| k == p.segment) else {
                continue;
            };
            let from = |i: usize| run.get(i).map_or(1.0, |r| r.1);
            let (lo, hi) = (from(at), from(at + 1));
            return SectionPoint {
                segment,
                // (each end as the next one's start)
                fraction: if p.fraction == 1.0 {
                    hi
                } else {
                    lo + (hi - lo) * p.fraction
                },
            };
        }
        p
    }
}

/// The curve a segment runs along, for its neighbour to be told on it or not.
#[derive(Clone, Copy)]
enum Carrier {
    Line(Straight),
    Circle {
        centre: Point2,
        radius: f64,
    },
    Ellipse {
        centre: Point2,
        major: Vec2,
        minor: Vec2,
    },
}

/// Lines end to end that are one: from where, along the first of them, and the slopes against it
/// that a line from there to the end of the last may have.
#[derive(Clone, Copy)]
struct Straight {
    from: Point2,
    way: UnitVec2,
    slopes: [f64; 2],
}

impl Straight {
    /// These lines and then the one from `start` to `end`, if they are one line: every vertex
    /// between them within `res` of it, and none a corner ([`CORNER`]). A side of a polygon of
    /// many turns by more, though its vertices may be as near the line past them.
    fn and(&self, start: Point2, end: Point2, res: f64) -> Option<Self> {
        let slope = |of: Vec2| {
            let along = self.way.dot(of);
            (along > 0.0).then(|| (along, self.way.cross(of) / along))
        };
        let (along, vertex) = slope(start - self.from)?;
        let (_, own) = slope(end - start)?;
        let [lo, hi] = self.slopes;
        let (near, turned) = (res / along, CORNER);
        let slopes = [
            lo.max(vertex - near).max(own - turned),
            hi.min(vertex + near).min(own + turned),
        ];
        let (_, whole) = slope(end - self.from)?;
        let [lo, hi] = slopes;
        (lo <= whole && whole <= hi).then_some(Self { slopes, ..*self })
    }
}

impl Carrier {
    /// The curve of the line or arc `s` and how far along it goes: a line's length, an arc's turn
    /// round it, signed. `None` for any other segment and for one that goes nowhere, for the match
    /// to read.
    fn of(s: &Segment) -> Option<(Self, f64)> {
        let (on, turn) = match *s {
            Segment::Line { start, end } => {
                let along = end - start;
                let straight = Straight {
                    from: start,
                    way: along.normalized()?,
                    slopes: [-CORNER, CORNER],
                };
                return Some((Self::Line(straight), along.length()));
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let by = fmath::atan2(v.y, v.x) - fmath::atan2(u.y, u.x);
                let radius = u.length();
                let turn = (by * sense.sign()).rem_euclid(TAU) * sense.sign();
                (Self::Circle { centre, radius }, turn)
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                ..
            } => {
                let minor = Vec2::new(-major.y, major.x) * ratio;
                (
                    Self::Ellipse {
                        centre,
                        major,
                        minor,
                    },
                    s.ellipse_angles()?.1,
                )
            }
            _ => return None,
        };
        (s.start() != s.end() && turn.abs() > MIN_SWEEP).then_some((on, turn))
    }

    /// Whether no point of one is farther than `res` from the other's at its angle; never for
    /// lines, which end.
    fn same(&self, other: &Self, res: f64) -> bool {
        match (*self, *other) {
            (
                Self::Circle { centre, radius },
                Self::Circle {
                    centre: c,
                    radius: r,
                },
            ) => centre.distance(c) + (radius - r).abs() <= res,
            (
                Self::Ellipse {
                    centre,
                    major,
                    minor,
                },
                Self::Ellipse {
                    centre: c,
                    major: a,
                    minor: b,
                },
            ) => {
                // Each of its axes is one of the other's, either way along it.
                let off = |p: Vec2, q: Vec2| (p - q).length().min((p + q).length());
                let axes = (off(major, a) + off(minor, b)).min(off(major, b) + off(minor, a));
                centre.distance(c) + axes <= res
            }
            _ => false,
        }
    }
}

/// A run of a section's segments along one curve: them, how far along it each goes and they all do
/// ([`Carrier::of`]), and that curve.
struct Run {
    of: Vec<(usize, f64)>,
    /// The sum over `of`, kept as it grows: a circle drawn in many arcs asks for it at each.
    turn: f64,
    on: Option<Carrier>,
}

impl Run {
    /// Takes the segments of `next` after its own.
    fn append(&mut self, next: &mut Self) {
        self.of.append(&mut next.of);
        self.turn += next.turn;
    }

    /// The curve it and `next` after it run along, where they are one run: the segments of `next`
    /// go on along its curve, one of their ends `res` from the other's start at most.
    fn goes_on(&self, next: &Self, segments: &[Segment], res: f64) -> Option<Carrier> {
        let at = |of: Option<&(usize, f64)>| segments.get(of?.0);
        let (a, b) = (at(self.of.last())?, at(next.of.first())?);
        if a.end().distance(b.start()) > res {
            return None;
        }
        let (on, other) = (self.on?, next.on?);
        if let (Carrier::Line(on), Carrier::Line(_)) = (on, other) {
            let mut lines = next.of.iter().map(|&(i, _)| segments.get(i));
            let all = lines.try_fold(on, |on, s| on.and(s?.start(), s?.end(), res));
            return all.map(Carrier::Line);
        }
        let (so_far, turn) = (self.turn, next.turn);
        let one =
            on.same(&other, res) && so_far * turn > 0.0 && (so_far + turn).abs() < TAU - FULL_TURN;
        one.then_some(on)
    }

    /// Its one segment, of the kept section's `segments`.
    fn segment(&self, segments: &[Segment]) -> Option<Segment> {
        let at = |of: Option<&(usize, f64)>| segments.get(of?.0);
        let (first, last) = (at(self.of.first())?, at(self.of.last())?);
        Some(match *first {
            Segment::Line { start, .. } => Segment::line(start, last.end()),
            Segment::Arc {
                centre,
                start,
                sense,
                ..
            } if self.of.len() > 1 => Segment::arc(centre, start, last.end(), sense),
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                sense,
                ..
            } if self.of.len() > 1 => {
                Segment::ellipse(centre, major, ratio, [start, last.end()], sense)
            }
            s => s,
        })
    }
}

impl Kept<'_> {
    /// The section with each run of lines along one line, of arcs along one circle, or along one
    /// ellipse, one segment, and all round a circle that circle, started where the section was. The
    /// vertices between are where it was drawn in parts and nothing of the curve, so the loft is
    /// the one through the side drawn whole (issue 1497). They lie within `res` of the first arc's
    /// curve, as every arc's do; an arc is taken along where its curve is within that of the first
    /// one's all round. A line is where no vertex is a corner ([`Straight::and`]).
    ///
    /// A run through the section's start is its first segment. All round an ellipse there is no
    /// one segment to take: its arcs stay as they are drawn.
    ///
    /// # Errors
    ///
    /// Those of `pay`, asked before each segment is read.
    fn on_whole_curves(&self, res: f64, pay: &mut Pay<'_>) -> Result<Whole<'_>, LoftError> {
        let as_kept = || Whole {
            section: Cow::Borrowed(self.section.as_ref()),
            runs: Vec::new(),
            joints: Vec::new(),
        };
        let segments = &self.section.segments;
        let mut runs: Vec<Run> = Vec::with_capacity(segments.len());
        for (i, s) in segments.iter().enumerate() {
            pay()?;
            let on = Carrier::of(s);
            let turn = on.map_or(1.0, |o| o.1);
            let mut one = Run {
                of: vec![(i, turn)],
                turn,
                on: on.map(|o| o.0),
            };
            let last = runs.last_mut();
            match last.and_then(|run| Some((run.goes_on(&one, segments, res)?, run))) {
                Some((on, run)) => {
                    run.on = Some(on);
                    run.append(&mut one);
                }
                None => runs.push(one),
            }
        }
        match all_round(&runs, segments, res) {
            Some(Some(circle)) => {
                let turn = runs.iter().map(|r| r.turn).sum();
                let of = runs.into_iter().flat_map(|r| r.of).collect();
                return Ok(self.along(vec![circle], &[Run { of, turn, on: None }]));
            }
            Some(None) => return Ok(as_kept()),
            None => {}
        }
        // Round the loop, the last run may go on along the first.
        let ends = matches!(runs.as_slice(),
            [first, .., last] if last.goes_on(first, segments, res).is_some());
        if ends
            && let Some(mut last) = runs.pop()
            && let Some(first) = runs.first_mut()
        {
            last.append(first);
            *first = last;
        }
        if runs.len() == segments.len() {
            return Ok(as_kept());
        }
        Ok(match runs.iter().map(|r| r.segment(segments)).collect() {
            Some(whole) => self.along(whole, &runs),
            None => as_kept(),
        })
    }

    /// The section on its whole curves, or as it is drawn.
    ///
    /// # Errors
    ///
    /// Those of `pay`, asked for each segment read on its curve.
    pub(super) fn read_by(
        &self,
        whole_curves: bool,
        res: f64,
        pay: &mut Pay<'_>,
    ) -> Result<Whole<'_>, LoftError> {
        if whole_curves {
            return self.on_whole_curves(res, pay);
        }
        Ok(Whole {
            section: Cow::Borrowed(self.section.as_ref()),
            runs: Vec::new(),
            joints: Vec::new(),
        })
    }

    /// The section of `segments`, each along one of `runs`.
    fn along(&self, segments: Vec<Segment>, runs: &[Run]) -> Whole<'_> {
        let from = |r: &Run| r.of.first().map_or(0, |&(i, _)| i);
        let joins = self.section.joins.as_ref();
        let joins = joins.map(|_| runs.iter().map(|r| self.section.joined(from(r))).collect());
        let shares = |r: &Run| {
            let total = r.turn;
            let mut before = 0.0;
            r.of.iter()
                .map(|&(i, turn)| {
                    let at = before / total;
                    before += turn;
                    (i, at)
                })
                .collect()
        };
        // Round a circle its first arc's start is one more vertex of it.
        let round = matches!(segments.as_slice(), [Segment::Circle { .. }]);
        let given = &self.section.segments;
        let joints = runs
            .iter()
            .flat_map(|r| r.of.iter().skip(usize::from(!round)))
            .filter(|&&(i, _)| !self.section.joined(i))
            .filter_map(|&(i, _)| Some(given.get(i)?.start()))
            .collect();
        Whole {
            section: Cow::Owned(Section {
                frame: self.section.frame,
                segments,
                joins,
            }),
            runs: runs.iter().map(shares).collect(),
            joints,
        }
    }
}

/// Whether the `runs` of `segments` go once round one curve and are all there is: the circle, from
/// the first one's start, the way they run, or `None` in it for an ellipse.
#[allow(clippy::option_option)] // round nothing, round what is no segment, round a circle
fn all_round(runs: &[Run], segments: &[Segment], res: f64) -> Option<Option<Segment>> {
    let first = runs.first()?;
    let on = first.on?;
    let next = runs.iter().cycle().skip(1);
    let mut joints = runs.iter().zip(next);
    let meet = |(a, b): (&Run, &Run)| {
        let at = |of: Option<&(usize, f64)>| segments.get(of?.0);
        let (Some(p), Some(q)) = (at(a.of.last()), at(b.of.first())) else {
            return false;
        };
        p.end().distance(q.start()) <= res
            && b.on.is_some_and(|c| c.same(&on, res))
            && b.turn * first.turn > 0.0
    };
    let turn: f64 = runs.iter().map(|r| r.turn).sum();
    if !joints.all(meet) || (turn.abs() - TAU).abs() > FULL_TURN {
        return None;
    }
    let at = segments.get(first.of.first()?.0)?;
    let (Segment::Arc { sense, .. }, Carrier::Circle { centre, radius }) = (*at, on) else {
        return Some(None);
    };
    let seam = (at.start() - centre).normalized()?;
    Some(Some(Segment::circle_from(centre, radius, seam, sense)))
}

/// Where a loft's walls are cut into the faces its sections were drawn in.
pub(super) struct Joints {
    /// The parameters along the sections of the skin's lines through their joints, increasing.
    at: Vec<f64>,
    sections: Vec<Traced>,
    res: f64,
}

/// One section of [`Joints`]: its curve of the skin, and the segments given that it runs over.
struct Traced {
    curve: NurbsCurve<3>,
    placed: Placed,
    /// The segments as given, and the length of the loop before each and in all.
    given: Vec<Piece>,
    before: Vec<f64>,
    total: f64,
}

impl Joints {
    /// The joints of the sections `given` as `drawn`, matched as `placed` and written as `curves`.
    ///
    /// # Errors
    ///
    /// Those of the search for each joint on its curve, under `budget` and `stop`.
    pub(super) fn new(
        given: &[Section],
        (drawn, placed): (&[Drawn], &[Placed]),
        curves: &[NurbsCurve<3>],
        res: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LoftError> {
        let pay = |visits: usize, budget: &mut Budget| {
            let meter = &mut Meter::new(budget, stop);
            meter.step(visits)?;
            meter.settle()
        };
        if drawn.iter().all(|d| d.joints.is_empty()) {
            return Ok(None);
        }
        let mut at = Vec::new();
        let mut sections = Vec::with_capacity(given.len());
        for (k, ((s, d), (p, c))) in given
            .iter()
            .zip(drawn)
            .zip(placed.iter().zip(curves))
            .enumerate()
        {
            if !d.joints.is_empty() {
                let knots = knot_points(c, |visits| pay(visits, budget))?;
                for j in &d.joints {
                    pay(knots.len(), budget)?;
                    let on = s.frame.origin() + *s.frame.x() * j.x + *s.frame.y() * j.y;
                    at.push(parameter((c, &knots), on, res, budget, stop)?);
                }
            }
            pay(s.segments.len(), budget)?;
            let pieces = pieces_in(k, &s.frame, &s.segments, p.a, p.s)?;
            let (before, total) = stations(&pieces);
            sections.push(Traced {
                curve: c.clone(),
                placed: p.clone(),
                given: pieces,
                before,
                total,
            });
        }
        at.sort_by(f64::total_cmp);
        Ok(Some(Self { at, sections, res }))
    }

    /// Where to cut the skin's face over `lo` to `hi`: at each joint in it, but for one that would
    /// leave a face an edge no longer than the resolution on some section.
    pub(super) fn inside(
        &self,
        (lo, hi): (f64, f64),
        meter: &mut Meter<'_>,
    ) -> Result<Vec<f64>, LoftError> {
        let mut out: Vec<f64> = Vec::new();
        let first = self.at.partition_point(|&t| t <= lo);
        for &t in self.at.iter().skip(first).take_while(|&&t| t < hi) {
            meter.step(4 * A_DERIVATIVE * self.sections.len())?;
            let before = out.last().copied().unwrap_or(lo);
            if self.apart(before, t)? && self.apart(t, hi)? {
                out.push(t);
            }
        }
        Ok(out)
    }

    /// Whether every section is more than the resolution from `a` to `b`.
    fn apart(&self, a: f64, b: f64) -> Result<bool, LoftError> {
        for s in &self.sections {
            if s.point(a)?.distance(s.point(b)?) <= self.res {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// For each section, which of the segments `wall` it runs over the skin's part over `lo` to
    /// `hi` does: those it has a length of, and any of no length after them.
    pub(super) fn sources(
        &self,
        wall: &[Vec<usize>],
        (lo, hi): (f64, f64),
        meter: &mut Meter<'_>,
    ) -> Result<Vec<Vec<usize>>, LoftError> {
        let mut out = Vec::with_capacity(wall.len());
        for (s, wall) in self.sections.iter().zip(wall) {
            meter.step(3 * A_DERIVATIVE + 6 * wall.len())?;
            let part = s.runs_over(wall, (lo, hi), self.res)?;
            out.push(if part.is_empty() { wall.clone() } else { part });
        }
        Ok(out)
    }
}

impl Traced {
    fn point(&self, t: f64) -> Result<Point3, LoftError> {
        Ok(Point3::from_array(
            self.curve.point(t, side(&self.curve, t))?,
        ))
    }

    /// Which of the segments `wall`, those of one wall, the curve runs over between `lo` and `hi`.
    ///
    /// An end at a vertex is that vertex, so a segment is told from its neighbours however short it
    /// is, as long as it is longer than `res`. One no longer is a point, of the part before it.
    fn runs_over(
        &self,
        wall: &[usize],
        (lo, hi): (f64, f64),
        res: f64,
    ) -> Result<Vec<usize>, LoftError> {
        let own = |i: &usize| Some((*self.given.get(*i)?, *self.before.get(*i)?));
        let (given, before): (Vec<Piece>, Vec<f64>) = wall.iter().filter_map(own).unzip();
        let along = |t: f64| -> Result<f64, LoftError> {
            let p = self.placed.local(self.point(t)?);
            Ok(nearest(&given, &before, p, 0.0))
        };
        let (a, m, b) = (along(lo)?, along(0.5 * (lo + hi))?, along(hi)?);
        let on = |from: f64, to: f64| (to - from).rem_euclid(self.total);
        // The given loop may run the other way.
        let forward = on(a, m) + on(m, b) <= self.total;
        let (a, b) = if forward { (a, b) } else { (b, a) };
        let ends = |i: usize| {
            let at = |i: usize| self.before.get(i).copied().unwrap_or(self.total);
            (at(i), at(i + 1))
        };
        // The vertex `at` is: a joint is on the whole curve, `res` from its vertex at most, and found
        // on the skin's curve within as much.
        let vertex = |at: f64| {
            let all = wall.iter().flat_map(|&i| <[f64; 2]>::from(ends(i)));
            let off = |v: &f64| (v - at).abs();
            let near = all.min_by(|v, w| off(v).total_cmp(&off(w)));
            near.filter(|v| off(v) <= 2.0 * res).unwrap_or(at)
        };
        let (from, length) = match (vertex(a), vertex(b)) {
            // (both ends beside one vertex: what is between them is all there is to go by)
            (v, w) if on(v, w) == 0.0 => (a, on(a, b)),
            (v, w) => (v, on(v, w)),
        };
        let to = from + length;
        let runs = |i: usize| {
            let (b, e) = ends(i);
            [0.0, self.total].iter().any(|round| {
                let (b, e) = (b + round, e + round);
                if e - b > res {
                    e.min(to) - b.max(from) > 0.5 * res
                } else {
                    from + 0.5 * res < b && b <= to + 0.5 * res
                }
            })
        };
        Ok(wall.iter().copied().filter(|&i| runs(i)).collect())
    }
}

/// The knots of `c` and its points there, `pay` asked for each first.
fn knot_points(
    c: &NurbsCurve<3>,
    mut pay: impl FnMut(usize) -> Result<(), LoftError>,
) -> Result<Vec<(f64, Point3)>, LoftError> {
    let mut out = Vec::new();
    for (t, _) in c.knot_vector().breakpoints() {
        pay(A_DERIVATIVE)?;
        out.push((t, Point3::from_array(c.point(t, side(c, t))?)));
    }
    Ok(out)
}

/// The parameter of the point `p` of the curve `c`: the one of its `knots` ([`knot_points`]) there,
/// if one is within `res` of it.
fn parameter(
    (c, knots): (&NurbsCurve<3>, &[(f64, Point3)]),
    p: Point3,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, LoftError> {
    let mut near: Option<(f64, f64)> = None;
    for &(t, on) in knots {
        let gap = on.distance(p);
        if gap <= res && near.is_none_or(|n| gap < n.1) {
            near = Some((t, gap));
        }
    }
    if let Some((t, _)) = near {
        return Ok(t);
    }
    let curve = Curve::Nurbs(Arc::new(c.clone()));
    let found = curve
        .invert_within(p, None, budget, stop)
        .map_err(|e| match e {
            CurveError::Exhausted(e) => LoftError::Exhausted(e),
            CurveError::Stopped => LoftError::Stopped(Stopped),
            e => LoftError::Defect(LoftDefect::Inversion(e)),
        })?;
    Ok(found.foot().at)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use core::f64::consts::FRAC_PI_2;

    use scx_num::budget::{Budget, Stop, Stopped};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::Segment;

    use super::super::error::LoftError;
    use super::super::section::Section;

    /// The quarter of radius 100 in `n` arcs and the chord back, begun at arc `start`.
    fn quarter(n: usize, start: usize) -> Section {
        let at = |i: usize| {
            let (s, c) = fmath::sin_cos(FRAC_PI_2 * i as f64 / n as f64);
            Point2::new(100.0 * c, 100.0 * s)
        };
        let arc = |i: usize| Segment::arc(Point2::ORIGIN, at(i), at(i + 1), Sense::Forward);
        let mut all: Vec<Segment> = (0..n).map(arc).collect();
        all.push(Segment::line(at(n), at(0)));
        all.rotate_left(start);
        Section::new(Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(), all)
    }

    /// Each segment is asked for once, before it is read, and a stop at any of them ends the walk
    /// there. The arcs are one, through the section's start too, and its turn is the sum of theirs.
    #[test]
    fn each_segment_is_paid_for_as_it_is_read() {
        for n in [1024, 4096] {
            for start in [0, n / 3] {
                let section = quarter(n, start);
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let kept = section.without_points(1e-5, budget, stop).unwrap();
                let walk = |end: usize| {
                    let mut asked = 0;
                    let whole = kept.on_whole_curves(1e-5, &mut || {
                        asked += 1;
                        if asked == end {
                            return Err(LoftError::Stopped(Stopped));
                        }
                        Ok(())
                    });
                    (whole, asked)
                };
                let (whole, asked) = walk(usize::MAX);
                let whole = whole.unwrap();
                assert_eq!(asked, n + 1);
                assert_eq!(whole.section.segments.len(), 2);
                assert_eq!(whole.joints.len(), n - 1);
                let arcs = whole.runs.iter().find(|r| r.len() == n).unwrap();
                for (i, &(_, share)) in arcs.iter().enumerate() {
                    assert!((share - i as f64 / n as f64).abs() < 1e-9, "{i}: {share}");
                }
                for end in [1, n / 2, n + 1] {
                    let (whole, asked) = walk(end);
                    assert!(matches!(whole, Err(LoftError::Stopped(_))));
                    assert_eq!(asked, end);
                }
            }
        }
    }
}
