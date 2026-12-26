// Written for solidcorex. Apache-2.0.
//! Every place two curves are within a distance of each other, proved to be all of them
//! ([`together`], row PF7867).
//!
//! [`Curve::meetings`] proves its list where the curves only cross. It does not where they run
//! together, or leave a common end at a small angle, though each such stretch can be proved by
//! itself. So here:
//!
//! 1. The runs it proves are taken. Two neighbours are one run where the piece between them is
//!    proved within the distance too (two copies of one traced curve, whose breaks a few
//!    distances apart end a run at each).
//! 2. At an end of either curve that lies on the other, the stretch from it along which the two
//!    are proved within the distance is one contact, that end's.
//! 3. What is left of the first curve is searched again, each part by itself, and has to be
//!    proved. If any is not, there is no answer.
//!
//! That a stretch of the first curve runs along one part of the second does not say that no
//! other part of the second is near it. So every point `x` of a stretch found has to have its
//! places on the second curve, those within the distance `r` of `x`, in one unbroken run: its
//! mate is in that run, so each of them is one contact with the stretch, at `r` itself. Say `x`
//! had two such places `p` and `q` with one between them farther than `r`, and let `o` be the
//! farthest from `x` between them. Then:
//!
//! - `p` and `q` are within `2 r` of each other, so on one piece of the second curve or on two
//!   that follow each other, where any others are proved `4 r` apart ([`corners`]).
//! - `|x - o| <= r / cos(T / 2)`, where one cone of half angle `T / 2 < pi / 2` holds every
//!   tangent of those pieces, so the chords from `p` to `o` and from `o` to `q`: seen from `o`, `p`
//!   and `q` are at least `pi - T` apart, and each within `asin(r / |x - o|)` of `x`.
//! - Where the curve `d` is smooth, `|x - d|` has no greatest value at such an `o` if
//!   `|d''| r / cos(T / 2) < |d'|^2`. That is proved of every piece.
//! - At a corner `o`, `x - o` is not ahead along the tangent into `o` and not behind along the
//!   one out of it. Every stretch of the first curve, those at its ends and between two others
//!   too, is proved to have no such `x` ([`Pair::clear`]).
//!
//! A second curve of which that is not proved (an edge out along a line and back beside it, or
//! one with a sharp corner beside the stretch) is read from the other curve instead, and where
//! neither is proved there is no answer.
//!
//! What is left of the first curve is searched, and a proved search gives one meeting for each
//! place. A place may hold a second contact, joined to the first by nothing within the
//! distance: a parabola 0.999 `r` under a line at its lowest, and 0.1 `r` beside it, has one on
//! either side of there. So a list with a meeting is an answer only where every place is one
//! whose tangents part ([`Curve::proved_places`]: `a = 0.05` rad), holds a meeting listed, has
//! no corner by it nor an end of one curve near the other on either side of a corner
//! ([`alone`]), and neither curve bends within a radius `R` of `1000 r` ([`bends_little`]). A
//! place told only by how one curve runs by the other ([`Curve::one_run`]) is no answer.
//! The first search's own list is held to the same; one that fails is taken no further than its
//! runs, and the steps above are gone through.
//!
//! Let the tangents of the two part either way round, and take two contacts of the place. The
//! directions of one curve lie in a cone, and there is a plane that has the other's cone on its
//! far side and is `a` or more from every direction of the first: over the stretch `M` of the
//! first between the contacts it goes at least `M sin a` up from the plane, the other not at
//! all. The two contacts' gaps differ by at most `2 r`, so `M <= 2 r / sin a`, 40.02 `r`. The
//! same with the two exchanged, so a corner in either stretch is that near the meeting. Paired
//! evenly along the two stretches, the gap at the part `s` is within `y M^2 / R`, `y = s (1 -
//! s)`, `M` the longer, of the straight mean of the two contacts' gaps, which is at most
//! `sqrt(r^2 - y D^2) <= r - y D^2 / 2 r`, `D >= M sin a` the difference of the two stretches'
//! chords. So it is at most `r` all along where `R >= 2 r / sin^2 a`, 801 `r`: they are one
//! contact.
//!
//! Where an end of both is in the place its tangents need part only one way round, both taken
//! away from that end. There is such a plane then too where both cones are narrower than `pi /
//! 2 - a` ([`WIDEST`]), and each contact is joined to that end's.
//!
//! Decided in that order for every pair; the second search is of other ranges than the first.

use std::cmp::Ordering;
use std::f64::consts::{PI, TAU};

use scx_curve::circle_gap::one_circle;
use scx_curve::proximity::TangentCone;
use scx_curve::{Curve, CurveError, Meeting, Meetings};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{atan2, cos};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::contact::farthest;
use crate::error::BooleanError;

/// The halvings that find how far a contact at an end reaches ([`Pair::contact_at`]): to a
/// millionth of the range. Where it stops decides nothing, the stretch is proved after.
const HALVINGS: u32 = 20;

/// The half angle of the tangent cones [`pieces`] cuts a curve for, rounding over a
/// 32nd of a turn: a circle's sixteenths.
const FLAT: f64 = 0.2;

/// The most halvings to such a piece.
const PIECE_HALVINGS: u32 = 10;

/// The most pieces, each tried against each.
const PIECES: usize = 64;

/// The most halvings of a stretch to tell its points from a corner ([`Pair::clear`]): past them
/// a kilometre is shorter than any coincidence.
const CORNER_HALVINGS: u32 = 48;

/// How many distances from a corner a meeting has to be for its place to be one contact: more
/// than the 40.02 either curve can be long between two contacts of one place (module docs).
const BY_CORNER: f64 = 50.0;

/// The least radius, in distances, either curve may bend within for a proved meeting to be one
/// contact (module docs: 801 is enough).
const LEAST_BEND: f64 = 1000.0;

/// The widest half angle of the tangents of either curve in a place that holds an end of both,
/// below `pi / 2 - 0.05` (module docs).
const WIDEST: f64 = 1.5;

/// The Newton steps to where a stretch passes a corner. They only place the range that is
/// bounded after.
const STEPS: u32 = 6;

/// Where two curves are within a distance of each other, all of it proved ([`together`]).
#[derive(Debug, Clone, Default)]
pub(crate) struct Together {
    /// The points they meet at, by the parameter of each.
    pub(crate) points: Vec<[f64; 2]>,
    /// The stretches they run together along.
    pub(crate) runs: Vec<Run>,
    /// The stretches they are within the distance of each other along from an end of one of
    /// them that lies on the other.
    pub(crate) from_ends: Vec<Run>,
}

impl Together {
    /// The same read from the other curve.
    pub(crate) fn turned(&self) -> Self {
        let turn = |x: &[Run]| x.iter().map(Run::turned).collect();
        Self {
            points: self.points.iter().map(|&[t, u]| [u, t]).collect(),
            runs: turn(&self.runs),
            from_ends: turn(&self.from_ends),
        }
    }

    /// Every stretch the two are within the distance of each other along.
    pub(crate) fn stretches(&self) -> impl Iterator<Item = &Run> {
        self.runs.iter().chain(&self.from_ends)
    }

    /// The ends of the runs, by the parameter of each of the two curves `c`, those within `r`.
    pub(crate) fn run_ends(&self, [c, d]: [&Curve; 2], r: f64) -> Vec<[f64; 2]> {
        self.runs
            .iter()
            .flat_map(Run::ends)
            .filter(|&[t, u]| c.point(t).distance(d.point(u)) <= r)
            .collect()
    }
}

/// Every place two curves over their ranges are within `r` of each other in space (module
/// docs). `None` where that is not proved, which is never the same as no place.
///
/// Two arcs of one circle within `r` ([`one_circle`]) need no second search: what they share is
/// the overlap of the two arcs.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`] from the searches.
pub(crate) fn together(
    [(c, over), (d, d_over)]: [(&Curve, Extent1d); 2],
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Together>, BooleanError> {
    let mut pair = Pair {
        c: (c, over),
        d: (d, d_over),
        r,
        budget,
        stop,
    };
    let Some(met) = pair.search(over)? else {
        return Ok(None);
    };
    let runs = runs(&met);
    let one = match (c, d) {
        (Curve::Circle(a), Curve::Circle(b)) => one_circle(a, over, b, d_over, r),
        _ => false,
    };
    if met.proved || one {
        let points = points(&met);
        if one || pair.one_contact_each(over, &points)? {
            return Ok(Some(Together {
                points,
                runs,
                from_ends: Vec::new(),
            }));
        }
    }
    if met.owed.is_some() {
        return Ok(None);
    }
    pair.complete(runs)
}

/// A place where a curve may turn at once.
struct Corner {
    at: Point3<Ivl>,
    /// The tangent into it and the one out of it, of any length.
    into: Vec3<Ivl>,
    out: Vec3<Ivl>,
    /// The farthest from it that a point may be with a place on either side of it within the
    /// distance: `r / cos(T / 2)`.
    limit: f64,
}

/// The corners of `c` over `over`, where the rest of what the module docs ask of the second
/// curve is proved: it is cut into pieces whose tangents are known to a cone, two that do not
/// follow each other are [`Curve::proved_apart`] by `4 r`, and the curve bends too little on
/// each to leave a point's distance and come back. `None` where any of it is not proved.
///
/// The last piece of a closed curve is followed by the first, and the joint is a corner. It is
/// closed where its two ends are proved one point ([`joint`]); two ends merely near each other
/// are two pieces near each other: `None`.
// perf: at most `PIECES` squared halves, a unit each, most told apart by their boxes, and one
// bound of the second derivative a piece, only for two curves whose meetings are not proved at
// once
fn corners(
    c: &Curve,
    over: Extent1d,
    r: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Corner>>, BooleanError> {
    let Some(pieces) = pieces(c, over) else {
        return Ok(None);
    };
    // One cone holds the tangents of both: of half angle `T / 2`, so with `T` below a half turn
    // it is convex and holds every chord along them too.
    let turn = |x: &TangentCone, y: &TangentCone| {
        let between = atan2(x.axis.cross(y.axis).length(), x.axis.dot(y.axis));
        let (h, k) = (x.half_angle, y.half_angle);
        (between + h + k).max(2.0 * h).max(2.0 * k)
    };
    let joint = joint(c, over);
    let closed = joint != Joint::Open;
    let last = pieces.len().saturating_sub(1);
    let mut turns: Vec<f64> = pieces.iter().map(|(_, k)| 2.0 * k.half_angle).collect();
    // the corners between two pieces, where the first ends and the second starts
    let mut joints = Vec::new();
    for (i, (x, along)) in pieces.iter().enumerate() {
        for (j, (y, next)) in pieces.iter().enumerate().skip(i + 1) {
            budget.charge(1)?;
            if j == i + 1 || (closed && i == 0 && j == last) {
                let t = turn(along, next);
                for k in [i, j] {
                    if let Some(most) = turns.get_mut(k) {
                        *most = most.max(t);
                    }
                }
                if j == i + 1 {
                    joints.push(([x.max(), y.min()], t));
                }
                if closed && i == 0 && j == last {
                    joints.push(([y.max(), x.min()], t));
                }
                continue;
            }
            match c.proved_apart(*x, c, *y, Length::from_mm(4.0 * r), stop) {
                Ok(true) => {}
                Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                Ok(false) | Err(_) => return Ok(None),
            }
        }
    }
    let mut inside = Vec::new();
    for (&(x, _), &turn) in pieces.iter().zip(&turns) {
        budget.charge(1)?;
        let Some(limit) = limit(r, turn).filter(|k| bends_little(c, x, k.max(LEAST_BEND * r)))
        else {
            return Ok(None);
        };
        inside.extend(sharp_knots(c, x).map(|t| Corner::of(c, [t, t], limit)));
    }
    let between = joints
        .into_iter()
        .filter(|([to, from], _)| joint == Joint::Corner || to == from);
    let between = between.filter_map(|(at, turn)| Some(Corner::of(c, at, limit(r, turn)?)));
    Ok(Some(inside.into_iter().chain(between).collect()))
}

/// The farthest from a place where a curve turns by at most `turn` that a point may be with
/// places on either side of it within `r` (module docs); `None` for half a turn or more.
fn limit(r: f64, turn: f64) -> Option<f64> {
    // widened by far more than the rounding here
    let turn = turn * (1.0 + 1e-9);
    (turn < PI * (1.0 - 1e-9)).then(|| r / cos(0.5 * turn) * (1.0 + 1e-6))
}

/// The knots inside `over` where `c` may have a corner: those as often repeated as the degree.
fn sharp_knots(c: &Curve, over: Extent1d) -> impl Iterator<Item = f64> + '_ {
    let n = if let Curve::Nurbs(n) = c {
        Some(n)
    } else {
        None
    };
    n.into_iter().flat_map(move |n| {
        n.knot_vector()
            .breakpoints_from(over.min())
            .take_while(move |&(t, _)| t < over.max())
            .filter(move |&(t, times)| t > over.min() && times >= n.degree())
            .map(|(t, _)| t)
    })
}

/// Whether no corner of either curve is so near a meeting, or an end of the other curve so
/// placed at one, that a place of a proved search may hold two contacts (module docs).
///
/// A knot the curve goes straight on through, its two tangents one direction to the rounding,
/// is no corner here (the quarters of a circle held as a NURBS curve).
// perf: two bounds for each corner of either curve, and one for each meeting beside each: a
// curve with none, as every conic and smooth trace, pays nothing
fn alone(pair: [(&Curve, Extent1d); 2], met: &[[f64; 2]], r: f64) -> bool {
    let [c, d] = pair;
    [(c, d, 0), (d, c, 1)]
        .into_iter()
        .all(|((c, over), (other, ends), own)| {
            let joint = (joint(c, over) == Joint::Corner).then(|| [over.max(), over.min()]);
            sharp_knots(c, over).map(|t| [t, t]).chain(joint).all(|at| {
                let mut k = Corner::of(c, at, r);
                let (turned, on) = (k.into.cross(k.out), k.into.dot(k.out));
                let straight = [turned.x, turned.y, turned.z]
                    .into_iter()
                    .all(|x| x.lo <= 0.0 && x.hi >= 0.0);
                if straight && on.lo > 0.0 {
                    return true;
                }
                let most = |v: Vec3<Ivl>| v.dot(v).sqrt().hi;
                let Some(far) = limit(r, atan2(most(turned), on.lo)) else {
                    return false;
                };
                k.limit = far;
                let off = |x: &Curve, t: f64| x.point_over(Ivl::from(t)) - k.at;
                [ends.min(), ends.max()]
                    .into_iter()
                    .all(|u| k.clears(off(other, u), r))
                    && met.iter().all(|m| {
                        let t = if own == 0 { m[0] } else { m[1] };
                        let v = off(c, t);
                        v.dot(v).sqrt().lo > BY_CORNER * far
                    })
            })
        })
}

/// How the two ends of a curve's range stand to each other.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Joint {
    /// Not proved to be one point.
    Open,
    /// One point the curve goes on through: a whole circle or ellipse.
    Smooth,
    /// One point the curve may turn at.
    Corner,
}

/// The joint of `c` over `over`: a NURBS curve's over all of its clamped knots, where its first
/// and last control points, which are its ends, are the same numbers with the same weight.
fn joint(c: &Curve, over: Extent1d) -> Joint {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let off = (over.length() - TAU).abs();
            if off <= 4.0 * f64::EPSILON * (over.max().abs() + TAU) {
                return Joint::Smooth;
            }
        }
        Curve::Nurbs(n) => {
            let same = |x: Option<&f64>, y: Option<&f64>| x == y;
            let weights = n.weights().unwrap_or_default();
            if n.knot_vector().is_clamped()
                && over == n.domain()
                && n.points().first() == n.points().last()
                && same(weights.first(), weights.last())
                && c.point(over.min()) == c.point(over.max())
            {
                return Joint::Corner;
            }
        }
        _ => {}
    }
    Joint::Open
}

impl Corner {
    /// Whether each point `v` from the corner is proved to have no places on both sides of it
    /// within `r` with the corner itself farther: within `r` of the corner or past its limit,
    /// or ahead of it along the tangent into it, or behind it along the one out of it.
    fn clears(&self, v: Vec3<Ivl>, r: f64) -> bool {
        self.off(v, r) || v.dot(self.into).lo > 0.0 || v.dot(self.out).hi < 0.0
    }

    /// Whether every `v` is within `r`, or longer than the limit.
    fn off(&self, v: Vec3<Ivl>, r: f64) -> bool {
        let long = v.dot(v).sqrt();
        long.hi <= r || long.lo > self.limit
    }

    /// The corner of `c` that it comes to at the first parameter and leaves from at the second.
    fn of(c: &Curve, [to, from]: [f64; 2], limit: f64) -> Self {
        let into = c.jet_over::<Ivl, 1>(Ivl::from(to), Approach::Below);
        let out = c.jet_over::<Ivl, 1>(Ivl::from(from), Approach::Above);
        let ([v], [w]) = (into.d, out.d);
        Self {
            at: out.point,
            into: v,
            out: w,
            limit,
        }
    }
}

/// Whether `|c''| limit < |c'|^2` is proved all along `over`.
fn bends_little(c: &Curve, over: Extent1d, limit: f64) -> bool {
    let mut work = vec![(over, 0)];
    while let Some((x, halved)) = work.pop() {
        let [v, w] = c.enclose_derivs_over::<2>(Ivl::new(x.min(), x.max())).d;
        if w.dot(w).sqrt().hi * limit * (1.0 + 1e-9) < v.dot(v).lo {
            continue;
        }
        // where it may turn at once first, so that no part holds a corner in it
        let (at, deeper) = corner_in(c, x).map_or_else(|| (x.mid(), 1), |t| (t, 0));
        let halves = Extent1d::new(x.min(), at).zip(Extent1d::new(at, x.max()));
        let Some((lo, hi)) = halves.filter(|_| halved + deeper <= PIECE_HALVINGS) else {
            return false;
        };
        work.extend([(hi, halved + deeper), (lo, halved + deeper)]);
    }
    true
}

/// `c` over `over` cut into pieces whose tangents lie in cones of half angle below [`FLAT`], in
/// its order; a curve is cut first where a corner may stand. `None` past [`PIECES`] of them.
fn pieces(c: &Curve, over: Extent1d) -> Option<Vec<(Extent1d, TangentCone)>> {
    let mut out: Vec<(Extent1d, TangentCone)> = Vec::new();
    let mut work = vec![(over, 0)];
    while let Some((x, halved)) = work.pop() {
        let cone = c.tangent_cone(x.min(), x.max());
        if let Some(cone) = cone.filter(|k| k.half_angle < FLAT) {
            out.push((x, cone));
        } else {
            let (at, deeper) = corner_in(c, x).map_or_else(|| (x.mid(), 1), |t| (t, 0));
            let halves = Extent1d::new(x.min(), at).zip(Extent1d::new(at, x.max()));
            let (lo, hi) = halves.filter(|_| halved + deeper <= PIECE_HALVINGS)?;
            // the first half next, so the pieces come in the curve's order
            work.extend([(hi, halved + deeper), (lo, halved + deeper)]);
        }
        if out.len() + work.len() > PIECES {
            return None;
        }
    }
    Some(out)
}

/// The place inside `x` where `c` may have a corner that is nearest its middle.
fn corner_in(c: &Curve, x: Extent1d) -> Option<f64> {
    let off = |t: &f64| (t - x.mid()).abs();
    sharp_knots(c, x).min_by(|s, t| off(s).total_cmp(&off(t)))
}

/// A stretch two curves run together along, and whether they run opposite ways.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Run {
    /// The range of each.
    pub(crate) over: [Extent1d; 2],
    /// Whether the second runs along it against the first.
    pub(crate) reversed: bool,
}

impl Run {
    /// The same read from the other curve.
    const fn turned(&self) -> Self {
        let [t, u] = self.over;
        Self {
            over: [u, t],
            reversed: self.reversed,
        }
    }

    /// Its two ends in the first curve's order, by the parameter of each curve.
    const fn ends(&self) -> [[f64; 2]; 2] {
        let [t, u] = self.over;
        if self.reversed {
            [[t.min(), u.max()], [t.max(), u.min()]]
        } else {
            [[t.min(), u.min()], [t.max(), u.max()]]
        }
    }
}

fn runs(met: &Meetings) -> Vec<Run> {
    met.meets
        .iter()
        .filter_map(|m| match *m {
            Meeting::Overlap { over, reversed, .. } => Some(Run { over, reversed }),
            Meeting::Point { .. } => None,
        })
        .collect()
}

fn points(met: &Meetings) -> Vec<[f64; 2]> {
    met.meets
        .iter()
        .filter_map(|m| match *m {
            Meeting::Point { t, .. } => Some(t),
            Meeting::Overlap { .. } => None,
        })
        .collect()
}

/// The two curves over their ranges, the distance, and what the searches run under.
struct Pair<'a> {
    c: (&'a Curve, Extent1d),
    d: (&'a Curve, Extent1d),
    r: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Pair<'_> {
    /// `x`, the curves' own refusals as `None`.
    fn read<T>(x: Result<T, CurveError>) -> Result<Option<T>, BooleanError> {
        match x {
            Ok(x) => Ok(Some(x)),
            Err(CurveError::Exhausted(x)) => Err(BooleanError::of_budget(x)),
            Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
            Err(_) => Ok(None),
        }
    }

    /// Where the first curve over `over` meets the second.
    fn search(&mut self, over: Extent1d) -> Result<Option<Meetings>, BooleanError> {
        let (d, d_over) = self.d;
        Self::read(
            self.c
                .0
                .meetings(over, d, d_over, self.r, self.budget, self.stop),
        )
    }

    /// Whether the two are proved within the distance along a path from `from` to `to`.
    fn near(&mut self, from: [f64; 2], to: [f64; 2]) -> Result<bool, BooleanError> {
        let along = self
            .c
            .0
            .proved_along(self.d.0, from, to, self.r, self.budget, self.stop);
        Ok(Self::read(along)?.unwrap_or(false))
    }

    /// The point of `on` nearest `p`, and how far it is.
    fn foot(
        &mut self,
        (on, over): (&Curve, Extent1d),
        p: Point3,
    ) -> Result<Option<(f64, f64)>, BooleanError> {
        let inv = Self::read(on.invert_within(p, Some(&over), self.budget, self.stop))?;
        Ok(inv.map(|inv| {
            let f = on.foot_within(&over, p, inv);
            (f.at, f.distance)
        }))
    }

    /// Every place the two are within the distance, `runs` stretches along which they are found
    /// to run together: read against whichever is proved to have one run of places at each
    /// point of them (module docs), the second first.
    fn complete(mut self, runs: Vec<Run>) -> Result<Option<Together>, BooleanError> {
        if let Some(out) = self.held(runs)? {
            return self.with_rest(out);
        }
        // read from the second, whose every other stretch is then searched
        (self.c, self.d) = (self.d, self.c);
        let Some(met) = self.search(self.c.1)?.filter(|x| x.owed.is_none()) else {
            return Ok(None);
        };
        let Some(out) = self.held(self::runs(&met))? else {
            return Ok(None);
        };
        Ok(self.with_rest(out)?.map(|x| x.turned()))
    }

    /// The stretches along which the two are within the distance: `runs` and those at the ends
    /// (module docs). `None` where a point of one is not proved to have its places on the
    /// second curve in one run.
    fn held(&mut self, runs: Vec<Run>) -> Result<Option<Together>, BooleanError> {
        let (d, d_over) = self.d;
        let Some(corners) = corners(d, d_over, self.r, self.budget, self.stop)? else {
            return Ok(None);
        };
        let runs = self.joined(runs)?;
        let mut out = Together {
            points: Vec::new(),
            runs,
            from_ends: Vec::new(),
        };
        self.at_ends(&mut out)?;
        self.closed_up(&mut out)?;
        let over = out.stretches().map(|x| x.over[0]).collect();
        Ok(self.clear(over, &corners)?.then_some(out))
    }

    /// `out` with what the two meet at outside its stretches, each part of the first curve left
    /// searched by itself. `None` where one is not proved, or may hold a contact that is
    /// neither a meeting found nor a stretch's ([`alone`]).
    fn with_rest(&mut self, mut out: Together) -> Result<Option<Together>, BooleanError> {
        let over = self.c.1;
        let mut held: Vec<Extent1d> = out.stretches().map(|x| x.over[0]).collect();
        held.sort_by(|x, y| x.min().total_cmp(&y.min()));
        // each meeting of a search, a stretch's own end among them
        let mut by: Vec<[f64; 2]> = Vec::new();
        let mut from = over.min();
        let last = [over.max(), over.max()];
        for [to, next] in held.iter().map(|t| [t.min(), t.max()]).chain([last]) {
            if let Some(rest) = Extent1d::new(from, to).filter(|x| x.min() < x.max()) {
                let Some(met) = self.search(rest)?.filter(|x| x.proved) else {
                    return Ok(None);
                };
                let met = points(&met);
                if !self.one_contact_each(rest, &met)? {
                    return Ok(None);
                }
                by.extend(met);
            }
            from = from.max(next);
        }
        // a meeting where a stretch ends is that stretch's
        by.retain(|&[t, _]| !held.iter().any(|x| x.contains_value(t, 0.0)));
        out.points.extend(by);
        Ok(Some(out))
    }

    /// Whether each contact of the first curve over `over` with the second is proved to be one
    /// with a meeting of `met`, which a proved search of that range gave (module docs).
    // perf: the search for places a second time, a bound of each curve's second derivative and
    // `alone`'s, only for two curves that meet
    fn one_contact_each(&mut self, over: Extent1d, met: &[[f64; 2]]) -> Result<bool, BooleanError> {
        if met.is_empty() {
            // no place at all: the two are proved apart
            return Ok(true);
        }
        let ((c, _), (d, d_over), r) = (self.c, self.d, self.r);
        let places = c
            .proved_places(over, d, d_over, r, self.stop)
            .map_err(|_| BooleanError::Cancelled)?;
        let Some(places) = places else {
            return Ok(false);
        };
        let ends = |x: Extent1d| [x.min(), x.max()];
        let [c_shut, d_shut] = [(c, over), (d, d_over)].map(|(k, x)| joint(k, x) != Joint::Open);
        // whether `x` holds the point at `t`, which has two names at a closed curve's joint
        let holds = |x: Extent1d, whole: Extent1d, shut: bool, t: f64| {
            x.contains_value(t, 0.0)
                || (shut
                    && ends(whole).contains(&t)
                    && ends(whole).into_iter().any(|t| x.contains_value(t, 0.0)))
        };
        let mut by = met.to_vec();
        for place in places {
            self.budget.charge(1)?;
            let [x, y] = place.at;
            let listed = met
                .iter()
                .any(|&[t, u]| holds(x, over, c_shut, t) && holds(y, d_over, d_shut, u));
            if !listed {
                return Ok(false);
            }
            if place.ends {
                let narrow = |k: &Curve, t: Extent1d| {
                    k.tangent_cone(t.min(), t.max())
                        .is_some_and(|k| k.half_angle < WIDEST)
                };
                if !(narrow(c, x) && narrow(d, y)) {
                    return Ok(false);
                }
                // its contacts are told from that end, so no corner may be by the end either
                for t in ends(over) {
                    for u in ends(d_over) {
                        if x.contains_value(t, 0.0)
                            && y.contains_value(u, 0.0)
                            && c.point(t).distance(d.point(u)) <= r
                        {
                            by.push([t, u]);
                        }
                    }
                }
            }
        }
        Ok(alone([self.c, self.d], &by, r)
            && bends_little(c, over, LEAST_BEND * r)
            && bends_little(d, d_over, LEAST_BEND * r))
    }

    /// Whether no point of the first curve over `held` has a place within the distance on
    /// either side of one of `corners` with the corner itself farther (module docs).
    // perf: about 20 points and two bounds for each corner beside each flat part of the first
    // curve, only for two curves whose meetings are not proved at once
    fn clear(&mut self, held: Vec<Extent1d>, corners: &[Corner]) -> Result<bool, BooleanError> {
        let all: Vec<&Corner> = corners.iter().collect();
        let mut work: Vec<_> = held.into_iter().map(|x| (x, all.clone(), 0)).collect();
        while let Some((x, mut near, halved)) = work.pop() {
            if near.is_empty() {
                continue;
            }
            self.stop.check().map_err(|_| BooleanError::Cancelled)?;
            self.budget.charge(1 + near.len() as u64)?;
            let jet = self
                .c
                .0
                .enclose_derivs_over::<1>(Ivl::new(x.min(), x.max()));
            let [along] = jet.d;
            near.retain(|k| {
                let v = jet.point - k.at;
                !(k.clears(v, self.r) || self.passes(x, along, k))
            });
            if near.is_empty() {
                continue;
            }
            let halves = Extent1d::new(x.min(), x.mid()).zip(Extent1d::new(x.mid(), x.max()));
            let Some((lo, hi)) = halves.filter(|_| halved < CORNER_HALVINGS) else {
                return Ok(false);
            };
            work.extend([(hi, near.clone(), halved + 1), (lo, near, halved + 1)]);
        }
        Ok(true)
    }

    /// Whether the first curve over `x`, its derivative there within `along`, is proved to pass
    /// the corner `k` within the distance, or beyond its limit, all the while it is neither
    /// ahead of it nor behind.
    ///
    /// Its heights along the tangents into and out of the corner both rise, or both fall, so it
    /// is behind the corner up to one place and ahead of it from another on: only between the
    /// two is its distance asked.
    fn passes(&self, x: Extent1d, along: Vec3<Ivl>, k: &Corner) -> bool {
        let c = self.c.0;
        let (f, g) = (along.dot(k.into), along.dot(k.out));
        let rises = f.lo > 0.0 && g.lo > 0.0;
        if !(rises || f.hi < 0.0 && g.hi < 0.0) {
            return false;
        }
        let o = k.at.map(Ivl::mid);
        let mut at = [x.mid(); 2];
        let mut step = 0.0_f64;
        for (t, e) in at.iter_mut().zip([k.into, k.out]) {
            let e = Vec3::new(e.x.mid(), e.y.mid(), e.z.mid());
            for _ in 0..STEPS {
                let jet = c.jet::<1>(*t, Approach::Above);
                let [v] = jet.d;
                *t = (*t - (jet.point - o).dot(e) / v.dot(e)).clamp(x.min(), x.max());
                step = step.max(self.r / (8.0 * v.length()));
            }
        }
        let [t, u] = at;
        let a = (t.min(u) - step).max(x.min());
        let b = (t.max(u) + step).min(x.max());
        if a.partial_cmp(&b) != Some(Ordering::Less) {
            return false;
        }
        let height = |t: f64, e: Vec3<Ivl>| (c.point_over(Ivl::from(t)) - k.at).dot(e);
        // behind it as far as `a`, ahead of it from `b` on, or the other way
        let sides = if rises {
            (a == x.min() || height(a, k.out).hi < 0.0)
                && (b == x.max() || height(b, k.into).lo > 0.0)
        } else {
            (a == x.min() || height(a, k.into).lo > 0.0)
                && (b == x.max() || height(b, k.out).hi < 0.0)
        };
        sides && k.off(c.point_over(Ivl::new(a, b)) - k.at, self.r)
    }

    /// Takes into the stretches of `out` what is left of the first curve beside one, or between
    /// two, and is all within the distance of an end of it, where it is proved to run on
    /// within the distance of the second curve too.
    fn closed_up(&mut self, out: &mut Together) -> Result<(), BooleanError> {
        let ((c, over), d) = (self.c, self.d);
        let mut all: Vec<&mut Run> = out.runs.iter_mut().chain(&mut out.from_ends).collect();
        all.sort_by(|x, y| x.over[0].min().total_cmp(&y.over[0].min()));
        for i in 0..=all.len() {
            let before = i
                .checked_sub(1)
                .and_then(|k| all.get(k))
                .map(|x| x.ends()[1]);
            let after = all.get(i).map(|x| x.ends()[0]);
            let range = [
                before.map_or_else(|| over.min(), |x| x[0]),
                after.map_or_else(|| over.max(), |x| x[0]),
            ];
            let Some(rest) = Extent1d::new(range[0], range[1]).filter(|x| x.min() < x.max()) else {
                continue;
            };
            if range
                .into_iter()
                .all(|t| farthest(c, rest, c.point(t)) > self.r)
            {
                continue;
            }
            let mut pair = |held: Option<[f64; 2]>, t: f64| -> Result<_, BooleanError> {
                Ok(match held {
                    Some(x) => Some(x),
                    None => self.foot(d, c.point(t))?.map(|(u, _)| [t, u]),
                })
            };
            let (from, to) = (pair(before, range[0])?, pair(after, range[1])?);
            let Some((from, to)) = from.zip(to) else {
                continue;
            };
            let Some(run) = all.get_mut(i.saturating_sub(1)) else {
                continue;
            };
            if (from[1] <= to[1]) != run.reversed && self.near(from, to)? {
                let u = Extent1d::new(from[1].min(to[1]), from[1].max(to[1]));
                let [t0, u0] = run.over;
                run.over = [t0.union(rest), u.map_or(u0, |u| u0.union(u))];
            }
        }
        Ok(())
    }

    /// `runs` in the first curve's order, two neighbours as one where the piece between them
    /// is proved within the distance.
    fn joined(&mut self, mut runs: Vec<Run>) -> Result<Vec<Run>, BooleanError> {
        runs.sort_by(|x, y| x.over[0].min().total_cmp(&y.over[0].min()));
        let mut out: Vec<Run> = Vec::with_capacity(runs.len());
        for run in runs {
            if let Some(last) = out.last_mut().filter(|x| x.reversed == run.reversed) {
                let ([_, from], [to, _]) = (last.ends(), run.ends());
                // onwards in both, never back over the second curve's seam
                let on = from[0] <= to[0] && (from[1] <= to[1]) != last.reversed;
                if on && (from == to || self.near(from, to)?) {
                    let ([t, u], [t1, u1]) = (last.over, run.over);
                    last.over = [t.union(t1), u.union(u1)];
                    continue;
                }
            }
            out.push(run);
        }
        Ok(out)
    }

    /// Adds to `out` the contacts at the ends of either curve that lie on the other and in no
    /// stretch of `out` yet, each as far along the first curve as it is proved.
    // perf: at most 8 stretches, each `HALVINGS` feet and one proof, only for two curves whose
    // meetings are not proved at once
    fn at_ends(&mut self, out: &mut Together) -> Result<(), BooleanError> {
        let ((c, over), (d, d_over)) = (self.c, self.d);
        let mut at: Vec<f64> = vec![over.min(), over.max()];
        for u in [d_over.min(), d_over.max()] {
            if let Some((t, gap)) = self.foot((c, over), d.point(u))?
                && gap <= self.r
            {
                at.push(t);
            }
        }
        for t in at {
            for end in [over.min(), over.max()] {
                // in a stretch that goes on that way: held already
                let beyond = |x: &Extent1d| if end > t { x.max() > t } else { x.min() < t };
                if out
                    .stretches()
                    .any(|Run { over: [x, _], .. }| x.contains_value(t, 0.0) && beyond(x))
                {
                    continue;
                }
                if let Some(x) = self.contact_at(t, end)? {
                    out.from_ends.push(x);
                }
            }
        }
        Ok(())
    }

    /// The stretch of the first curve from `t` towards `end` proved within the distance of the
    /// second: as far as it is within half of it, so that what is left starts clear of the
    /// proof's own bound. `None` where the curves are not proved within it at all.
    fn contact_at(&mut self, t: f64, end: f64) -> Result<Option<Run>, BooleanError> {
        let ((c, _), (d, d_over)) = (self.c, self.d);
        if t == end {
            return Ok(None);
        }
        let Some((start, gap)) = self.foot((d, d_over), c.point(t))? else {
            return Ok(None);
        };
        if gap > 0.5 * self.r {
            return Ok(None);
        }
        let (mut on, mut off) = ((t, start), end);
        for _ in 0..HALVINGS {
            let mid = 0.5 * (on.0 + off);
            match self.foot((d, d_over), c.point(mid))? {
                Some((u, gap)) if gap <= 0.5 * self.r => on = (mid, u),
                _ => off = mid,
            }
        }
        if on.0 == t {
            return Ok(None);
        }
        // the start's other name, where the second curve is closed there
        let p = c.point(t);
        for u in [start, d_over.min(), d_over.max()] {
            if d.point(u).distance(p) <= self.r && u != on.1 && self.near([t, u], [on.0, on.1])? {
                let range = |x: f64, y: f64| Extent1d::new(x.min(y), x.max(y));
                let reversed = (on.0 > t) != (on.1 > u);
                let over = range(t, on.0).zip(range(u, on.1));
                return Ok(over.map(|(t, u)| Run {
                    over: [t, u],
                    reversed,
                }));
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath::sin_cos;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{LEAST_BEND, Pair, Run, Together, alone, bends_little, corners, together};

    const R: f64 = 1e-5;

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The circle of radius 10 about `(0, 10 + up, 0)`, its start at the lowest point.
    fn wheel(up: f64) -> Curve {
        let f = Frame::new(Point3::new(0.0, 10.0 + up, 0.0), Vec3::Z, -Vec3::Y).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap())
    }

    fn floor() -> Curve {
        Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::X).unwrap())
    }

    fn read(c: (&Curve, Extent1d), d: (&Curve, Extent1d)) -> Option<Together> {
        together([c, d], R, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// An arc that starts on a line it is tangent to leaves it at no angle, so that its contact
    /// is one at the distance itself is not proved: no answer, and never a contact past
    /// `sqrt(2 * 10 r)`, where the distance ends. One that starts across the line has that
    /// contact alone. Raised past the distance it has none, proved.
    #[test]
    fn an_arc_leaving_a_line_from_its_end_has_that_contact_alone_where_it_is_told() {
        let (line, along) = (floor(), over(-5.0, 5.0));
        let turn = over(0.0, 1.0);
        let far = (20.0 * R).sqrt();
        // the arc from where it touches the line, and from where it crosses it
        for (down, turn, told) in [
            (0.0, turn, false),
            (-1.0, over(0.451_026_811_796_262, 1.0), true),
        ] {
            let arc = wheel(down);
            for swapped in [false, true] {
                let got = if swapped {
                    read((&line, along), (&arc, turn)).map(|x| x.turned())
                } else {
                    read((&arc, turn), (&line, along))
                };
                assert!(got.is_some() || !told, "{down} {swapped}");
                let Some(got) = got else { continue };
                assert!(got.runs.is_empty(), "{got:?}");
                let on = got.stretches().map(|x| x.over[0].max());
                for t in on.chain(got.points.iter().map(|x| x[0])) {
                    assert!(10.0 * (t - turn.min()) <= far, "{got:?}");
                }
                assert!(got.stretches().count() + got.points.len() == 1, "{got:?}");
            }
        }
        let clear = read((&wheel(1e-4), turn), (&line, along)).unwrap();
        assert!(
            clear.points.is_empty() && clear.stretches().count() == 0,
            "{clear:?}"
        );
    }

    /// A U on the sphere of radius 100 about the origin: out along the parallel `z = heights[0]`
    /// from the angle `-0.05` to `0.05`, by a meridian to `z = heights[1]` and back along that
    /// parallel, a quadratic arc each, the pieces' breaks at `breaks` of `0..1`.
    fn there_and_back(heights: [f64; 2], breaks: [f64; 2]) -> Curve {
        let (sin, cos) = sin_cos(0.05);
        let at = |z: f64, side: f64| {
            let rho = (1e4 - z * z).sqrt();
            Vec3::new(rho * cos, side * rho * sin, z)
        };
        let [out, back] = heights;
        let ends = [at(out, -1.0), at(out, 1.0), at(back, 1.0), at(back, -1.0)];
        // each arc's centre, and the middle control point where its end tangents meet
        let centres = [
            Vec3::new(0.0, 0.0, out),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, back),
        ];
        let (mut points, mut weights) = (vec![ends[0]], vec![1.0]);
        for (k, o) in centres.into_iter().enumerate() {
            let (a, b) = (ends[k] - o, ends[k + 1] - o);
            let half = (a + b) * 0.5;
            // cos^2 of half the angle
            let c2 = half.dot(half) / a.dot(a);
            points.extend([o + half * (1.0 / c2), ends[k + 1]]);
            weights.extend([c2.sqrt(), 1.0]);
        }
        let [p, q] = breaks;
        let knots = vec![0.0, 0.0, 0.0, p, p, q, q, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let points = points.into_iter().map(|v| [v.x, v.y, v.z]).collect();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// A limb of a U along another copy of the U whose limbs, 0.05 apart, take other parts of
    /// the range: at the middle of the limb a coarse look along the copy finds its other limb
    /// nearer. The run is read the way the two really go, from either of them. The limbs stop
    /// short of the corners, which are square: beside one the copy is not proved to be alone.
    #[test]
    fn a_limb_of_a_curve_out_and_back_runs_along_its_own_copy() {
        let x = there_and_back([0.025, -0.025], [0.8, 0.84]);
        let y = there_and_back([0.025, -0.025], [0.16, 0.2]);
        let against = there_and_back([-0.025, 0.025], [0.16, 0.2]);
        let whole = over(0.0, 1.0);
        for (limb, on_y, on_against) in [
            (over(0.0, 0.78), over(0.0, 0.16), over(0.2, 1.0)),
            (over(0.86, 1.0), over(0.2, 1.0), over(0.0, 0.16)),
        ] {
            for (mate, on, reversed) in [(&y, on_y, false), (&against, on_against, true)] {
                for swapped in [false, true] {
                    let got = if swapped {
                        read((mate, whole), (&x, limb)).unwrap().turned()
                    } else {
                        read((&x, limb), (mate, whole)).unwrap()
                    };
                    let at = |r: &&Run| r.over[0].contains_value(limb.mid(), 0.0);
                    let runs: Vec<&Run> = got.stretches().filter(at).collect();
                    assert_eq!(runs.len(), 1, "{got:?}");
                    assert_eq!(runs[0].reversed, reversed, "{got:?}");
                    assert!(runs[0].over[1].contains_value(on.mid(), 0.0), "{got:?}");
                    assert!(on.contains_value(runs[0].over[1].mid(), 0.0), "{got:?}");
                }
            }
        }
    }

    /// An edge out along the equator `0.35 R` above it, round past its end and back `0.9 R`
    /// below. Either leg runs along the whole of the equator, so a run found along one of them
    /// leaves none of the equator to search and says nothing of the other: no answer, from
    /// either curve, and never one leg alone.
    #[test]
    fn an_edge_out_and_back_along_another_is_not_read_as_one_of_its_legs() {
        let legs = there_and_back([0.35 * R, -0.9 * R], [0.45, 0.55]);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let equator =
            Curve::Circle(Circle::new(f, Length::from_mm(100.0), Sense::Forward).unwrap());
        let (whole, arc) = (over(0.0, 1.0), over(-0.04, 0.04));
        assert!(read((&legs, whole), (&equator, arc)).is_none());
        assert!(read((&equator, arc), (&legs, whole)).is_none());
    }

    /// Two such edges, each with its legs near both of the other's: which leg runs along which
    /// is not told, so there is no answer.
    #[test]
    fn two_edges_out_and_back_within_the_distance_are_not_told_apart() {
        let x = there_and_back([0.35 * R, -0.35 * R], [0.45, 0.55]);
        let y = there_and_back([0.3 * R, -0.3 * R], [0.3, 0.4]);
        let whole = over(0.0, 1.0);
        for (a, b) in [(&x, &y), (&y, &x)] {
            assert!(read((a, whole), (b, whole)).is_none());
        }
    }

    /// The curve through `points`, in units of the distance, straight between them.
    fn path(points: &[[f64; 2]]) -> Curve {
        let n = points.len() - 1;
        let inner = (0..=n).map(|k| k as f64 / n as f64);
        let knots = [0.0].into_iter().chain(inner).chain([1.0]).collect();
        let points = points.iter().map(|p| [p[0] * R, p[1] * R, 0.0]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// The line through `from` along the unit `way`, both in units of the distance.
    fn ray(from: [f64; 2], way: [f64; 2]) -> Curve {
        let [p, v] = [from.map(|x| x * R), way].map(|[x, y]| Vec3::new(x, y, 0.0));
        Curve::Line(Line::new(Point3::new(p.x, p.y, p.z), v).unwrap())
    }

    /// What `complete` answers of the two, told of `known` alone.
    fn told(
        c: (&Curve, Extent1d),
        d: (&Curve, Extent1d),
        known: Run,
        swapped: bool,
    ) -> Option<Together> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (c, d, run) = if swapped {
            (d, c, known.turned())
        } else {
            (c, d, known)
        };
        let pair = Pair {
            c,
            d,
            r: R,
            budget: &mut budget,
            stop: &stop,
        };
        let got = pair.complete(vec![run]).unwrap();
        got.map(|x| if swapped { x.turned() } else { x })
    }

    /// A V whose limbs stand 24 degrees either side of a segment along its middle, from 1.12 to
    /// 2.4 of the distance from the corner: the whole segment is near either limb, and the
    /// corner near none of it. Told of one limb's run alone, neither curve's reading ends with
    /// that one.
    #[test]
    fn one_limb_of_a_bend_never_stands_for_both() {
        let (sin, cos) = sin_cos(24.0_f64.to_radians());
        let bend = path(&[[1e5 * cos, -1e5 * sin], [0.0; 2], [1e5 * cos, 1e5 * sin]]);
        let part = over(1.12 * R, 2.4 * R);
        // the feet on a limb of the segment's ends, by the parameter of either limb
        let foot = [part.min(), part.max()].map(|x| 0.5 * x * cos);
        for known in [
            Run {
                over: [part, over(0.5 - foot[1], 0.5 - foot[0])],
                reversed: true,
            },
            Run {
                over: [part, over(0.5 + foot[0], 0.5 + foot[1])],
                reversed: false,
            },
        ] {
            for swapped in [false, true] {
                let got = told((&floor(), part), (&bend, over(0.0, 1.0)), known, swapped);
                // no answer, or the bend searched whole: both limbs its one meeting there
                let alone = got.is_some_and(|x| x.stretches().count() > 0);
                assert!(!alone, "swapped {swapped}, known {known:?}");
            }
        }
    }

    /// The V that turns by 0.78 only, its limbs 20 distances long, and a segment beside its left
    /// limb from abreast of the corner out: 0.93 of the distance from that limb all along, 1.005
    /// from the corner where it starts, and there 0.996 from the right limb. That second
    /// contact is not joined to the first within the distance. `shut` closes the V far off with
    /// its corner as the joint. `from` is where the segment starts.
    fn shallow(shut: bool, from: f64) -> (Curve, Curve, Extent1d, [Run; 2]) {
        let (s, c) = sin_cos(0.39);
        let ([left, right], long) = ([[-c, s], [c, s]], 20.0);
        let far = [left, right].map(|v| v.map(|x| x * long));
        let bend = if shut {
            path(&[[0.0; 2], far[1], far[0], [0.0; 2]])
        } else {
            path(&[far[0], [0.0; 2], far[1]])
        };
        // the parameter of the place `x` out along the left limb, and the right one
        let at = |x: f64, on_right: bool| match (shut, on_right) {
            (false, false) => 0.5 - 0.5 * x / long,
            (false, true) => 0.5 + 0.5 * x / long,
            (true, false) => 1.0 - x / (3.0 * long),
            (true, true) => x / (3.0 * long),
        };
        let part = over(from * R, 4.0 * R);
        let pair = |t: [f64; 2], u: [f64; 2]| Run {
            over: [
                over(t[0] * R, t[1] * R),
                over(u[0].min(u[1]), u[0].max(u[1])),
            ],
            reversed: u[1] < u[0],
        };
        let runs = [
            pair([from, 4.0], [from, 4.0].map(|t| at(1.005 * s + t, false))),
            // its feet on the right limb, within the distance up to 0.1
            pair(
                [0.0, 0.08],
                [0.0, 0.08].map(|t| at(1.005 * s + t * (s * s - c * c), true)),
            ),
        ];
        (ray([0.0, 1.005], left), bend, part, runs)
    }

    /// The contacts of a segment with either limb of a shallow V, its corner inside the curve or
    /// the joint of a closed one, are two. Told of either alone, neither curve's reading ends
    /// with that one.
    #[test]
    fn one_limb_of_a_shallow_bend_never_stands_for_both() {
        for shut in [false, true] {
            let (line, bend, part, runs) = shallow(shut, 0.0);
            for known in runs {
                for swapped in [false, true] {
                    let got = told((&line, part), (&bend, over(0.0, 1.0)), known, swapped);
                    let Some(got) = got else { continue };
                    let right = |u: f64| (u > 0.5) != shut;
                    let on: Vec<bool> = got
                        .stretches()
                        .map(|x| right(x.over[1].mid()))
                        .chain(got.points.iter().map(|x| right(x[1])))
                        .collect();
                    assert!(on.contains(&true) && on.contains(&false), "{shut} {got:?}");
                }
            }
        }
    }

    /// The same segment from half a distance further out is near the one limb alone: that is
    /// what both readings answer, though the V turns there and its joint is a corner.
    #[test]
    fn a_stretch_clear_of_a_corner_is_the_one_contact_there() {
        for shut in [false, true] {
            let (line, bend, part, [known, _]) = shallow(shut, 0.5);
            let got = told((&line, part), (&bend, over(0.0, 1.0)), known, false).unwrap();
            assert!(
                got.points.is_empty() && got.stretches().count() == 1,
                "{got:?}"
            );
        }
    }

    /// A path along a line `0.9` of the distance above it, then up, down and up again in the
    /// next `0.3`: clear of the line, near it at the dip, clear. All of what follows the
    /// straight part is within the distance of its end, and the dip is a contact of its own.
    /// Told of the straight part, or of nothing, neither reading leaves the dip out.
    #[test]
    fn a_dip_right_past_the_end_of_a_run_is_not_left_out() {
        let dips = [[-20.0, 0.9], [0.0, 0.9], [0.1, 1.1], [0.2, 0.9], [0.3, 1.1]];
        let (dips, whole) = (path(&dips), over(0.0, 1.0));
        let (line, along) = (floor(), over(-40.0 * R, 40.0 * R));
        let known = Run {
            over: [over(0.0, 0.25), over(-20.0 * R, 0.0)],
            reversed: false,
        };
        let (c, d) = ((&dips, whole), (&line, along));
        for got in [
            told(c, d, known, false),
            told(d, c, known.turned(), false).map(|x| x.turned()),
            read(c, d),
            read(d, c).map(|x| x.turned()),
        ] {
            let Some(got) = got else { continue };
            let ends = got.stretches().map(|x| x.over[0].max());
            let last = ends.chain(got.points.iter().map(|x| x[0]));
            // the path is clear of the line at 0.5, and again from 0.875 on
            assert!(last.fold(0.0, f64::max) > 0.5, "{got:?}");
        }
    }

    /// A crossing of a V's limb is one contact from 50 distances off the corner, over the cosine
    /// of half its turn: 54.06 for this one. Nearer it is not taken for one. An end of the
    /// other curve near both limbs is not either, however far the crossing.
    #[test]
    fn a_meeting_near_a_corner_is_not_taken_for_one_contact() {
        let (_, bend, _, _) = shallow(false, 0.0);
        let (sin, cos) = sin_cos(0.39);
        let long = path(&[
            [-200.0, 200.0 * sin / cos],
            [0.0; 2],
            [200.0, 200.0 * sin / cos],
        ]);
        let limb = 200.0 / cos;
        let whole = over(0.0, 1.0);
        for (off, held) in [(53.0, false), (55.0, true)] {
            let across = ray([off * cos, 0.0], [0.0, 1.0]);
            let up = off * sin * R;
            let met = [[up, 0.5 + 0.5 * off / limb]];
            let far = over(-900.0 * R, 900.0 * R);
            assert_eq!(
                alone([(&across, far), (&long, whole)], &met, R),
                held,
                "{off}"
            );
            // the same through the reading that is proved at once
            for (x, y) in [
                ((&across, far), (&long, whole)),
                ((&long, whole), (&across, far)),
            ] {
                assert_eq!(read(x, y).is_some(), held, "{off}");
            }
            let turned = met.map(|[t, u]| [u, t]);
            assert_eq!(
                alone([(&long, whole), (&across, far)], &turned, R),
                held,
                "{off}"
            );
        }
        for (up, held) in [(1.005, false), (0.995, true), (1.09, true)] {
            let above = ray([0.0, up], [0.0, 1.0]);
            let on = over(0.0, 50.0 * R);
            assert_eq!(alone([(&above, on), (&bend, whole)], &[], R), held, "{up}");
        }
    }

    /// The two sides of the least radius a curve may bend within for its meetings to be told.
    #[test]
    fn a_curve_bends_little_from_a_thousand_distances_on() {
        for (radius, little) in [(990.0, false), (1010.0, true)] {
            let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let c = Circle::new(f, Length::from_mm(radius * R), Sense::Forward).unwrap();
            let (c, turn) = (Curve::Circle(c), over(0.5, 2.5));
            assert_eq!(bends_little(&c, turn, LEAST_BEND * R), little, "{radius}");
            // crossed once, square to it
            let (up, on) = (ray([0.0; 2], [0.0, 1.0]), over(0.0, 2e3 * R));
            assert_eq!(read((&c, turn), (&up, on)).is_some(), little, "{radius}");
            assert_eq!(read((&up, on), (&c, turn)).is_some(), little, "{radius}");
        }
    }

    /// A line and a parabola whose lowest place is 0.999 of the distance under it and 0.1 beside
    /// it, so just out of reach there and within it on either side, 48 distances off. It is
    /// smooth and bends within no radius below 1100: two contacts a search may take for one.
    /// Neither reading answers with one alone.
    #[test]
    fn a_curve_just_out_of_reach_between_two_contacts_is_not_read_as_one() {
        let half = 96.0;
        let deep = half * half / 2200.0;
        let at = |x: f64, y: f64| [x * R, (y - 0.999) * R, 0.1 * R];
        let points = vec![at(-half, deep), at(0.0, -deep), at(half, deep)];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let low = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        assert!(low.point(0.5).to_vec().length() > R);
        for t in [0.25, 0.75] {
            let p = low.point(t);
            assert!(Vec3::new(0.0, p.y, p.z).length() < 0.12 * R, "{p:?}");
        }
        let (line, along, whole) = (floor(), over(-half * R, half * R), over(0.0, 1.0));
        for got in [
            read((&low, whole), (&line, along)),
            read((&line, along), (&low, whole)).map(|x| x.turned()),
        ] {
            let Some(got) = got else { continue };
            let mids = got.stretches().map(|x| x.over[0].mid());
            let all: Vec<f64> = mids.chain(got.points.iter().map(|x| x[0])).collect();
            assert!(
                all.iter().any(|t| *t < 0.5) && all.iter().any(|t| *t > 0.5),
                "{got:?}"
            );
        }
    }

    /// Three pairs that meet by both ends of the first curve and are apart between, though one
    /// quantity of the first along the second rises or bends one way all along: a chord across
    /// the gap of a circle's arc, a curve out past the end of a line and back, and one that
    /// passes a line below and beside it at once. Neither reading answers with one end alone.
    #[test]
    fn a_curve_near_another_by_both_its_ends_alone_is_not_read_as_one_contact() {
        let bent = |poles: [[f64; 3]; 3]| {
            let points = poles.map(|p| p.map(|x| x * R)).to_vec();
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        let gap = 0.002;
        let (sin, cos) = sin_cos(gap);
        let chord = Line::new(Point3::new(cos, 0.0, 0.0), Vec3::Y).unwrap();
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let round = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        let whole = over(0.0, 1.0);
        // (5 - 4.8 s^2, 0.2 s^2 + 0.05 s, 0) and (20 s, 0.9 (s^2 - 1), 0.8 + 0.05 s), s in -1..1
        let past = bent([[0.2, 0.15, 0.0], [9.8, -0.2, 0.0], [0.2, 0.25, 0.0]]);
        let beside = bent([[-20.0, 0.0, 0.75], [0.0, -1.8, 0.8], [20.0, 0.0, 0.85]]);
        for (c, c_over, d, d_over) in [
            (
                Curve::Line(chord),
                over(-sin, sin),
                Curve::Circle(round),
                over(gap, std::f64::consts::TAU - gap),
            ),
            (past, whole, floor(), over(-1.0, 0.0)),
            (beside, whole, floor(), over(-1.0, 1.0)),
        ] {
            let (c, d) = ((&c, c_over), (&d, d_over));
            for got in [read(c, d), read(d, c).map(|x| x.turned())] {
                let Some(got) = got else { continue };
                let mids = got.stretches().map(|x| x.over[0].mid());
                let all: Vec<f64> = mids.chain(got.points.iter().map(|x| x[0])).collect();
                let mid = c_over.mid();
                assert!(
                    all.iter().any(|t| *t < mid) && all.iter().any(|t| *t > mid),
                    "{got:?}"
                );
            }
        }
    }

    /// The circle of radius 100 about the origin, a quarter to each quarter of `0..1`.
    fn ring() -> Curve {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let at = [
            [1, 0],
            [1, 1],
            [0, 1],
            [-1, 1],
            [-1, 0],
            [-1, -1],
            [0, -1],
            [1, -1],
            [1, 0],
        ];
        let points = at.map(|[x, y]| [100.0 * f64::from(x), 100.0 * f64::from(y), 0.0]);
        let weights = (0..9).map(|k| if k % 2 == 0 { 1.0 } else { w }).collect();
        let knots = vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        let knots = KnotVector::new(2, knots).unwrap();
        let n = NurbsCurve::new(knots, points.to_vec(), Some(weights)).unwrap();
        Curve::Nurbs(Arc::new(n))
    }

    /// An arc over the joint of a closed curve it lies on runs along it on either side of the
    /// joint, and nowhere else.
    #[test]
    fn an_arc_over_the_joint_of_a_closed_curve_runs_along_both_its_sides() {
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let round = Curve::Circle(Circle::new(f, Length::from_mm(100.0), Sense::Forward).unwrap());
        let (ring, arc, whole) = (ring(), over(-0.3, 0.4), over(0.0, 1.0));
        for swapped in [false, true] {
            let got = if swapped {
                read((&ring, whole), (&round, arc)).unwrap().turned()
            } else {
                read((&round, arc), (&ring, whole)).unwrap()
            };
            let long: f64 = got.stretches().map(|x| x.over[0].length()).sum();
            assert!(
                (long - 0.7).abs() < 1e-6 && got.points.is_empty(),
                "{got:?}"
            );
        }
    }

    /// Two copies of a curve straight between its 481 points, as a trace on a linear net gives
    /// it, are one run: every one of its corners is told from the contact it lies in.
    #[test]
    fn a_curve_with_a_corner_at_every_knot_runs_along_its_copy() {
        let at = |k: u32| {
            let (s, c) = sin_cos(f64::from(k) / 480.0);
            [1e7 * c, 1e7 * s]
        };
        let there: Vec<[f64; 2]> = (0..=480).map(at).collect();
        let back: Vec<[f64; 2]> = there.iter().rev().copied().collect();
        let whole = over(0.0, 1.0);
        for (points, reversed) in [(&there, false), (&back, true)] {
            let got = read((&path(&there), whole), (&path(points), whole)).unwrap();
            let runs: Vec<&Run> = got.stretches().collect();
            assert!(got.points.is_empty() && runs.len() == 1, "{got:?}");
            assert_eq!((runs[0].over, runs[0].reversed), ([whole; 2], reversed));
        }
    }

    /// A curve out and back beside itself, and one that turns right back at a corner, have no
    /// reading.
    #[test]
    fn a_curve_near_itself_or_turned_right_back_has_no_corners_told() {
        let of = |c: &Curve| {
            corners(c, over(0.0, 1.0), R, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .map(|x| x.len())
        };
        assert_eq!(of(&path(&[[0.0, 0.0], [90.0, 0.0], [90.0, 90.0]])), Some(1));
        assert_eq!(
            of(&path(&[[0.0, 0.0], [90.0, 0.0], [90.0, 3.0], [0.0, 3.0]])),
            None
        );
        assert_eq!(of(&path(&[[0.0, 0.0], [90.0, 0.0], [0.0, 1e-9]])), None);
    }
}
