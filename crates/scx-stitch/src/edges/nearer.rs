// Written for solidcorex. Apache-2.0.
//! Which of two curves a third lies nearer to, all along it: whose edge it is where two bodies'
//! edges lie beside each other ([`Build::bodies`](super::Build)).
//!
//! The curve has an owner only where the owner is nowhere farther than the other by more than the
//! rounding of the distances, and somewhere nearer by more than it. So a curve that lies on its owner
//! keeps it also where the other touches it. Places are read first ([`PLACES`] and the two ends):
//! two that tell opposite ways settle that there is no owner. That they agree is no proof for the
//! stretches between them, so those are bounded:
//!
//! | the curves | on a stretch |
//! |---|---|
//! | one within rounding of its owner all along | nothing is nearer: one bound on their whole distance, for circles and ellipses in closed form |
//! | three lines | the distance from a segment is convex along a line, and a plane beyond which the other segment does not reach bounds its distance from below by a linear function: compared at the stretch's ends |
//! | any other | proved within a length of the one and farther than that from the other |
//!
//! A stretch that is not settled is halved, up to [`LINES`] or [`CURVES`] of them. What is not
//! settled then has no owner.

use scx_curve::circle_gap::{arc_apart, arc_gap};
use scx_curve::{Curve, CurveError, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, GapError, Short, curve_curve_gap};

use super::foot;
use crate::error::StitchError;

/// The places read between the ends, evenly apart.
const PLACES: u32 = 7;
/// The most stretches read of three lines.
const LINES: usize = 256;
/// The most stretches read of other curves, each by a search of its own.
const CURVES: usize = 32;
/// The most one search may take, in units: a pair that straddles the length it is held to would
/// take all there is, where half of the stretch may be settled at once.
const SEARCH: u64 = 4096;
/// The same for the search whether two curves are one to rounding: the bounds that find it need no
/// search.
const COPY: u64 = 64;

/// A curve over a stretch of it.
type Part<'a> = (&'a Curve, &'a Extent1d);

/// Which of two curves another lies nearer to ([`nearer`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Nearer {
    /// The first, by this much more than rounding at the place read where the two differ most.
    First(f64),
    /// The second, by this much.
    Second(f64),
    /// On both all along, to rounding.
    Alike,
    /// Neither all along, or not proved.
    Doubt,
}

/// A place of the curve and what is read there.
#[derive(Clone, Copy)]
struct Place {
    t: f64,
    at: Point3,
    /// The nearest point of each of the two, and its distance.
    feet: [(Point3, f64); 2],
    /// What the difference of the two distances may be off by.
    off: f64,
}

/// The curves asked of, and what they are read with.
struct Read<'a, 'b> {
    it: Part<'a>,
    to: [Part<'a>; 2],
    mine: &'b mut Budget,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

/// Which of the two of `to` the curve `it` lies nearer to, all along `it` (see the module).
///
/// # Errors
///
/// [`StitchError::Exhausted`] when `mine` or `budget` runs out, [`StitchError::Cancelled`] when
/// `stop` is set.
pub(super) fn nearer(
    it: Part<'_>,
    to: [Part<'_>; 2],
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Nearer, StitchError> {
    let mut read = Read {
        it,
        to,
        mine,
        budget,
        stop,
    };
    let (lo, len) = (it.1.min(), it.1.length());
    // How much nearer each is where it is the nearer one, at most.
    let mut most = [0.0_f64; 2];
    // What two copies of one curve may be apart by, at the largest coordinate read.
    let (mut on, mut off) = ([true; 2], 0.0_f64);
    let mut ends = [None; 2];
    for n in 0..=PLACES + 1 {
        let t = match n {
            0 => lo,
            n if n > PLACES => it.1.max(),
            n => lo + len * f64::from(n) / f64::from(PLACES + 1),
        };
        let Some(place) = read.place(t)? else {
            return Ok(Nearer::Doubt);
        };
        let [a, b] = place.feet.map(|f| f.1);
        for (slot, by) in most.iter_mut().zip([b - a, a - b]) {
            *slot = slot.max(by - place.off);
        }
        off = off.max(place.off);
        match n {
            0 => ends[0] = Some(place),
            n if n > PLACES => ends[1] = Some(place),
            _ => {}
        }
        if n == 0 || n > PLACES {
            for (on, d) in on.iter_mut().zip([a, b]) {
                *on &= d <= place.off;
            }
        }
        if most.iter().all(|&by| by > 0.0) {
            return Ok(Nearer::Doubt);
        }
    }
    let [Some(first), Some(last)] = ends else {
        return Ok(Nearer::Doubt);
    };
    let lines = [it, to[0], to[1]]
        .iter()
        .all(|(c, _)| matches!(c, Curve::Line(_)));
    // Whether it lies on each all along, to rounding. A line's distance from a segment is largest
    // at an end.
    if !lines {
        on = [
            read.within(it.1, 0, off, COPY)?,
            read.within(it.1, 1, off, COPY)?,
        ];
    }
    let owner = match most {
        [a, _] if a > 0.0 => 0,
        [_, b] if b > 0.0 => 1,
        _ if on == [true; 2] => return Ok(Nearer::Alike),
        _ => return Ok(Nearer::Doubt),
    };
    let held = on.get(owner) == Some(&true) || read.all_along(owner, (first, last), lines)?;
    Ok(match (held, owner, most) {
        (false, ..) => Nearer::Doubt,
        (true, 0, [by, _]) => Nearer::First(by),
        (true, _, [_, by]) => Nearer::Second(by),
    })
}

impl Read<'_, '_> {
    /// One step, paid for before it is taken.
    fn pay(&mut self, units: u64) -> Result<(), StitchError> {
        self.stop.check()?;
        Ok(self.budget.charge(units)?)
    }

    /// The two distances at `t`; `None` where one is not read.
    fn place(&mut self, t: f64) -> Result<Option<Place>, StitchError> {
        self.pay(4)?;
        let at = self.it.0.point(t);
        let own = size(at).max(reach(self.it.0, t));
        let (mut feet, mut off) = ([(at, 0.0); 2], 0.0);
        for ((c, over), slot) in self.to.into_iter().zip(&mut feet) {
            let Ok(found) = foot(c, at, over, self.mine, self.budget, self.stop)? else {
                return Ok(None);
            };
            // past an end of an open conic the end is not the nearest
            let f = c.foot_within(over, at, found);
            let scale = own.max(size(f.point)).max(reach(c, f.at));
            let free = found.foot().distance;
            if matches!(c, Curve::Parabola(_) | Curve::Hyperbola(_))
                && f.distance > free + rounding(free, scale)
            {
                return Ok(None);
            }
            if !f.distance.is_finite() {
                return Ok(None);
            }
            *slot = (f.point, f.distance);
            off += rounding(f.distance, scale);
        }
        Ok(Some(Place { t, at, feet, off }))
    }

    /// `f` on at most `most` units of what is left; whether what is left is less than that is given
    /// with its answer.
    fn search<T>(
        &mut self,
        most: u64,
        f: impl FnOnce(&mut Budget, &Stop) -> T,
    ) -> Result<(T, bool), StitchError> {
        let left = self.mine.remaining().min(self.budget.remaining());
        let mut own = Budget::new(most.min(left));
        let out = f(&mut own, self.stop);
        self.mine.charge(own.used().min(left))?;
        self.budget.charge(own.used().min(left))?;
        Ok((out, left < most))
    }

    /// Whether the curve over `part` is proved to lie within `far` of the one named `n`, by a
    /// search of at most `most` units.
    fn within(
        &mut self,
        part: &Extent1d,
        n: usize,
        far: f64,
        most: u64,
    ) -> Result<bool, StitchError> {
        let Some(&(to, over)) = self.to.get(n) else {
            return Ok(false);
        };
        let it = self.it.0;
        self.pay(1)?;
        if let Some(gap) = turn_gap(it, part, to)
            && gap <= far
            && self.arc_within(gap, part, n, far)?
        {
            return Ok(true);
        }
        // the bounds that need no search read both nets
        self.pay(1 + points(it) + points(to))?;
        let (got, last) = self.search(most, |m, stop| {
            curve_curve_gap(it, part, to, over, Aim::Against(far), m, stop)
        })?;
        match got {
            Ok(b) => Ok(b.exceeds(far) == Some(false)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(StitchError::Cancelled),
            Err(GapError::Undecided { reached, why, .. }) => match (reached.exceeds(far), why) {
                (None, Short::Exhausted(e)) if last => Err(e.into()),
                (way, _) => Ok(way == Some(false)),
            },
            Err(_) => Ok(false),
        }
    }

    /// Whether the arc over `part`, within `gap` of the whole circle or ellipse of the one named
    /// `n` ([`turn_gap`]), is within `far` of the arc that one is; `false` proves nothing.
    ///
    /// The points of that turn within `gap` of the arc's run one way round as the arc is run
    /// through. With both ends of the run on the other arc it stays there, unless it passes over all
    /// that one leaves out. It does not where the middle of that is farther from the arc than the
    /// gap. An end beside the other arc adds its own distance and the gap once more, and what is
    /// left out half its length at most, where it is too short to tell.
    fn arc_within(
        &mut self,
        gap: f64,
        part: &Extent1d,
        n: usize,
        far: f64,
    ) -> Result<bool, StitchError> {
        let Some(&(to, over)) = self.to.get(n) else {
            return Ok(false);
        };
        let mut beside = 0.0_f64;
        for t in [part.min(), part.max()] {
            let Some(p) = self.place(t)? else {
                return Ok(false);
            };
            let Some(&(_, d)) = p.feet.get(n) else {
                return Ok(false);
            };
            beside = beside.max(d);
        }
        let most = 2.0 * gap + beside;
        let left_out = (core::f64::consts::TAU - over.length()).max(0.0);
        if most + 0.5 * left_out * widest(to) <= far {
            return Ok(true);
        }
        if most > far {
            return Ok(false);
        }
        self.pay(2)?;
        let (it, middle) = (self.it.0, to.point(over.max() + 0.5 * left_out));
        let Ok(found) = foot(it, middle, part, self.mine, self.budget, self.stop)? else {
            return Ok(false);
        };
        let d = it.foot_within(part, middle, found).distance;
        let scale = size(middle).max(reach(it, part.min()));
        Ok(d > gap + rounding(d, scale))
    }

    /// Whether the curve over `part` is proved to lie `far` or more from the one named `n`.
    fn apart(&mut self, part: &Extent1d, n: usize, far: f64) -> Result<bool, StitchError> {
        let Some(&(to, over)) = self.to.get(n) else {
            return Ok(false);
        };
        let it = self.it.0;
        self.pay(1)?;
        if let (Curve::Circle(a), Curve::Circle(b)) = (it, to)
            && arc_apart(a, *part, b) >= far
        {
            return Ok(true);
        }
        let far = Length::from_mm(far);
        let (got, last) = self.search(SEARCH, |m, stop| {
            it.proved_apart_within(*part, to, *over, far, m, stop)
        })?;
        match got {
            Err(CurveError::Exhausted(e)) if last => Err(e.into()),
            Err(CurveError::Stopped) => Err(StitchError::Cancelled),
            other => Ok(other.unwrap_or(false)),
        }
    }

    /// Whether the one named `owner` is proved no farther than the other between the two places,
    /// by more than rounding.
    fn all_along(
        &mut self,
        owner: usize,
        (first, last): (Place, Place),
        lines: bool,
    ) -> Result<bool, StitchError> {
        let most = if lines { LINES } else { CURVES };
        let (mut open, mut read) = (vec![(first, last)], 0);
        while let Some((a, b)) = open.pop() {
            read += 1;
            if read > most {
                return Ok(false);
            }
            let mid = 0.5 * (a.t + b.t);
            let Some(part) = Extent1d::new(a.t, b.t).filter(|_| a.t < mid && mid < b.t) else {
                return Ok(false);
            };
            let Some(m) = self.place(mid)? else {
                return Ok(false);
            };
            let far = |p: &Place| {
                let [x, y] = p.feet.map(|f| f.1);
                if owner == 0 { (x, y) } else { (y, x) }
            };
            let (near, away) = far(&m);
            if near > away + m.off {
                return Ok(false);
            }
            let settled = if lines {
                self.beyond(owner, (&a, &b), &m)
            } else {
                let between = 0.5 * (near + away);
                self.within(&part, owner, between, SEARCH)?
                    && self.apart(&part, 1 - owner, between)?
            };
            if !settled {
                open.extend([(m, b), (a, m)]);
            }
        }
        Ok(true)
    }

    /// Three lines between the places `a` and `b`: whether the owner's distance is at most the
    /// other's, to rounding.
    ///
    /// With `n` a unit vector and `q` and `r` the other segment's ends, every point `x` is at least
    /// the lesser of `(x - q) . n` and `(x - r) . n` from it. Along a line that is concave, and the
    /// distance from the owner convex, so the difference is largest at an end. `n` is taken from
    /// the place `m` between, square to the other line where the foot is no end of it, so that
    /// neither product grows with the segment's length.
    fn beyond(&self, owner: usize, (a, b): (&Place, &Place), m: &Place) -> bool {
        let near = |p: &Place| p.feet.get(owner).map(|f| f.1);
        let ends = [a, b];
        // on the owner at both ends, and so between them
        if ends.iter().all(|p| near(p).is_some_and(|d| d <= p.off)) {
            return true;
        }
        let (Some(&(other, over)), Some(&(at, _))) =
            (self.to.get(1 - owner), m.feet.get(1 - owner))
        else {
            return false;
        };
        let Curve::Line(line) = other else {
            return false;
        };
        let tips = [over.min(), over.max()].map(|t| other.point(t));
        let along: Vec3 = line.direction() * (1.0 / line.direction().length());
        let mut n = m.at - at;
        if !tips.contains(&at) {
            n = n - along * n.dot(along);
        }
        let long = n.length();
        if !(long.is_finite() && long > 0.0) {
            return false;
        }
        let n = n * (1.0 / long);
        ends.iter().all(|p| {
            let least = tips.map(|q| (p.at - q).dot(n));
            near(p).is_some_and(|d| d <= least[0].min(least[1]) + p.off)
        })
    }
}

/// How far the circle or ellipse `a` over `part` is at most from the whole of `b`, one of the same
/// kind; `None` for others, and for two circles too unlike for the nearest points to run one way
/// round.
///
/// Two ellipses are set against each other angle for angle, either way round and from either end of
/// the long axis: the difference is then the centres' and those of the two half axes, weighed by
/// a cosine and a sine.
fn turn_gap(a: &Curve, part: &Extent1d, b: &Curve) -> Option<f64> {
    match (a, b) {
        (Curve::Circle(a), Curve::Circle(b)) => {
            let (ra, rb) = (a.radius().mm(), b.radius().mm());
            let near = (a.frame().origin() - b.frame().origin()).length() <= 0.25 * ra
                && (ra - rb).abs() <= 0.25 * ra
                && a.frame().z().as_vec().dot(b.frame().z().as_vec()).abs() >= 0.9;
            near.then(|| arc_gap(a, *part, b))
        }
        (Curve::Ellipse(a), Curve::Ellipse(b)) => {
            let half = |e: &Ellipse| {
                let f = e.frame();
                [
                    f.x().as_vec() * e.semi_x().mm(),
                    f.y().as_vec() * e.semi_y().mm(),
                ]
            };
            let apart = |(p, q): (Vec3, Vec3)| (p - q).length().min((p + q).length());
            let [ax, ay] = half(a);
            let [bx, by] = half(b);
            let centres = (a.frame().origin() - b.frame().origin()).length();
            Some(centres + apart((ax, bx)) + apart((ay, by)))
        }
        _ => None,
    }
}

/// The larger radius of a circle or an ellipse.
fn widest(c: &Curve) -> f64 {
    match c {
        Curve::Circle(c) => c.radius().mm(),
        Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
        _ => f64::INFINITY,
    }
}

/// The control points read of a curve.
fn points(c: &Curve) -> u64 {
    match c {
        Curve::Nurbs(n) => n.points().len() as u64,
        _ => 0,
    }
}

/// The largest coordinate of `p`.
fn size(p: Point3) -> f64 {
    p.x.abs().max(p.y.abs()).max(p.z.abs())
}

/// The size of the terms `curve`'s point at `t` is the sum of, a spline's left out: they are as
/// large as its points, unless its weights differ widely.
fn reach(curve: &Curve, t: f64) -> f64 {
    match curve {
        Curve::Line(l) => size(l.origin()).max(t.abs() * l.direction().length()),
        Curve::Circle(c) => size(c.frame().origin()).max(c.radius().mm()),
        Curve::Ellipse(e) => size(e.frame().origin()).max(e.semi_x().mm().max(e.semi_y().mm())),
        _ => 0.0,
    }
}

/// What a distance `d` read between points of terms as large as `scale` may be off by: the
/// rounding of the point and of the foot, and the certified foot search's own `1e-12` of it.
fn rounding(d: f64, scale: f64) -> f64 {
    2.0 * rounding_of_copies(scale).mm() + 1.0e-12 * d
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Ellipse, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    type Over = (Curve, Extent1d);

    fn over(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    /// The segment from `x = 0` to 20 at height `z0` there and `z1` here, from the far end if `back`.
    fn segment(z0: f64, z1: f64, back: bool) -> Over {
        let (mut a, mut b) = (Point3::new(0.0, 0.0, z0), Point3::new(20.0, 0.0, z1));
        if back {
            (a, b) = (b, a);
        }
        (Curve::Line(Line::new(a, b - a).unwrap()), over(0.0, 1.0))
    }

    /// A cubic from 0 to 20 along x at height `z`, bent up by some of `bump` between 3.25 and 4.25:
    /// `bump` at the middle one of its controls.
    fn bumped(z: f64, bump: f64, back: bool) -> Over {
        let mut knots = vec![0.0; 4];
        knots.extend([3.25, 3.5, 3.75, 4.0, 4.25]);
        knots.extend([20.0; 4]);
        let n = knots.len() - 4;
        let mut points: Vec<[f64; 3]> = (0..n)
            .map(|k| {
                // a line is met by the knots' means
                let x = knots[k + 1..k + 4].iter().sum::<f64>() / 3.0;
                [x, 0.0, if k == 4 { z + bump } else { z }]
            })
            .collect();
        if back {
            points.reverse();
            knots.reverse();
            for t in &mut knots {
                *t = 20.0 - *t;
            }
        }
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        (Curve::Nurbs(Arc::new(c)), over(0.0, 20.0))
    }

    fn ring(z: f64, lean: f64, seam: f64) -> Over {
        let x = Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0);
        let up = Vec3::new(lean, 0.0, 1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
        let c = Circle::new(frame, Length::from_mm(6.0), Sense::Forward).unwrap();
        (Curve::Circle(c), over(0.0, core::f64::consts::TAU))
    }

    fn ask(it: &Over, to: [&Over; 2]) -> Nearer {
        let (mut mine, mut budget) = (Budget::unlimited(), Budget::unlimited());
        let to = to.map(|(c, i)| (c, i));
        nearer((&it.0, &it.1), to, &mut mine, &mut budget, &Stop::new()).unwrap()
    }

    /// The answer of `it` for `a` and `b`, the same whichever is asked first.
    fn both(it: &Over, a: &Over, b: &Over) -> Nearer {
        let got = ask(it, [a, b]);
        let turned = match ask(it, [b, a]) {
            Nearer::First(d) => Nearer::Second(d),
            Nearer::Second(d) => Nearer::First(d),
            other => other,
        };
        assert_eq!(got, turned);
        got
    }

    /// Two segments that lie nearer to one of two others over most of their length, at each of seven
    /// places between the ends and by their largest distances too, and to the other near one end: no
    /// owner. Moved so that the one stays the nearer, it is the owner.
    #[test]
    fn a_segment_nearer_to_another_at_one_end_has_no_owner() {
        let u = 1.0e-6;
        for turn in 0..16 {
            let back = |k: u32| turn >> k & 1 == 1;
            let x = segment(0.0, 0.0, back(0));
            let y = segment(60.0 * u, 60.0 * u, back(1));
            let p = segment(39.0 * u, -39.0 * u, back(2));
            let q = segment(21.0 * u, 99.0 * u, back(3));
            assert_eq!(both(&x, &p, &q), Nearer::Doubt, "{turn}");
            assert_eq!(both(&y, &q, &p), Nearer::Doubt, "{turn}");
            let p = segment(20.0 * u, -39.0 * u, back(2));
            let own = both(&x, &p, &q);
            assert!(matches!(own, Nearer::First(_)), "{turn}: {own:?}");
        }
    }

    /// Two others that cross at the middle, one of them the segment itself: it is the owner though
    /// the two are one point there.
    #[test]
    fn a_segment_on_its_owner_may_touch_the_other() {
        let x = segment(0.0, 0.0, false);
        for z in [[-4.0e-6, 4.0e-6], [0.0, 4.0e-6]] {
            for back in [false, true] {
                let across = segment(z[0], z[1], back);
                let got = both(&x, &segment(0.0, 0.0, back), &across);
                assert!(matches!(got, Nearer::First(_)), "{z:?}: {got:?}");
            }
        }
    }

    /// A bend between two of the places read, 0.000004 high: the straight copies are told from the
    /// bent one, the bent one has no owner among two straight ones, and only copies are alike.
    #[test]
    fn a_bend_between_the_places_is_seen() {
        for turn in 0..8 {
            let back = |k: u32| turn >> k & 1 == 1;
            let bent = |k| bumped(0.0, 6.0e-6, back(k));
            let flat = |k| bumped(0.0, 0.0, back(k));
            assert_eq!(both(&bent(0), &flat(1), &flat(2)), Nearer::Doubt, "{turn}");
            assert_eq!(both(&flat(0), &bent(1), &flat(2)), Nearer::Doubt, "{turn}");
            assert_eq!(both(&bent(0), &bent(1), &bent(2)), Nearer::Alike, "{turn}");
            assert_eq!(both(&flat(0), &flat(1), &flat(2)), Nearer::Alike, "{turn}");
        }
    }

    /// The bend takes the curve past the middle between two others: nearer to the lower at every
    /// place read, and to the upper on the bend.
    #[test]
    fn a_bend_towards_the_other_leaves_no_owner() {
        for turn in 0..8 {
            let back = |k: u32| turn >> k & 1 == 1;
            let (low, high) = (bumped(-1.0e-6, 0.0, back(1)), bumped(4.0e-6, 0.0, back(2)));
            let far = bumped(0.0, 6.0e-6, back(0));
            assert_eq!(both(&far, &low, &high), Nearer::Doubt, "{turn}");
            let near = bumped(0.0, 0.5e-6, back(0));
            let got = both(&near, &low, &high);
            assert!(matches!(got, Nearer::First(_)), "{turn}: {got:?}");
        }
    }

    /// Circles, their seams in other places: the nearer of two, on it or beside it, and none where
    /// the other leans across it.
    #[test]
    fn a_circle_goes_to_the_nearer_one() {
        for seam in [0.0, 0.6131, 1.226, 1.9, core::f64::consts::PI] {
            let it = ring(0.0, 0.0, 0.4);
            let far = ring(5.0e-6, 0.0, seam);
            for own in [ring(0.0, 0.0, seam), ring(-1.0e-6, 0.0, seam)] {
                let got = both(&it, &own, &far);
                assert!(matches!(got, Nearer::First(_)), "{seam}: {got:?}");
            }
            let on = ring(0.0, 0.0, seam);
            assert_eq!(both(&it, &on, &ring(0.0, 0.0, 1.0)), Nearer::Alike);
            let across = ring(0.0, 1.0e-6, seam);
            let beside = ring(3.0e-6, 0.0, seam);
            assert_eq!(both(&it, &beside, &across), Nearer::Doubt, "{seam}");
        }
    }

    /// Arcs of one circle, cut where the seams of two cylinders are: a short one, and the long rest.
    /// An arc on the other side of the cuts is no copy.
    #[test]
    fn an_arc_is_told_like_its_circle() {
        let whole = core::f64::consts::TAU;
        for cut in [0.6131, 1.226, 1.9, core::f64::consts::PI, 6.2] {
            let arc = |z: f64, a: f64, b: f64, seam: f64| {
                let (c, _) = ring(z, 0.0, seam);
                (c, over(a - seam, b - seam))
            };
            let short = |z: f64, seam: f64| arc(z, 0.0, cut, seam);
            let long = |z: f64, seam: f64| arc(z, cut, whole, seam);
            for seam in [0.0, cut - whole] {
                let (one, two) = (short(0.0, 0.0), long(0.0, 0.0));
                assert_eq!(both(&one, &short(0.0, seam), &one), Nearer::Alike, "{cut}");
                assert_eq!(both(&two, &long(0.0, seam), &two), Nearer::Alike, "{cut}");
                for (it, own, far) in [
                    (&one, short(0.0, seam), short(4.0e-6, 0.0)),
                    (&two, long(0.0, seam), long(4.0e-6, 0.0)),
                    (&one, short(1.0e-6, seam), short(4.0e-6, 0.0)),
                    (&two, long(-1.0e-6, seam), long(4.0e-6, 0.0)),
                ] {
                    let got = both(it, &own, &far);
                    assert!(matches!(got, Nearer::First(_)), "{cut} {seam}: {got:?}");
                }
                // on one circle and joined at both ends, but the other way round
                let got = both(&one, &long(0.0, seam), &long(0.0, 0.0));
                assert_eq!(got, Nearer::Doubt, "{cut} {seam}");
            }
        }
    }

    /// An ellipse and its copies from the other end of the long axis or turned over, whole and in
    /// part, and one beside it.
    #[test]
    fn an_ellipse_is_told_like_a_circle() {
        let whole = core::f64::consts::TAU;
        let oval = |z: f64, x: f64, up: f64, i: Extent1d| {
            let at = Point3::new(1.0, 2.0, z);
            let frame = Frame::new(at, Vec3::new(0.0, 0.0, up), Vec3::new(x, 0.0, 0.0)).unwrap();
            let [a, b] = [7.0, 5.0].map(Length::from_mm);
            (
                Curve::Ellipse(Ellipse::new(frame, a, b, Sense::Forward).unwrap()),
                i,
            )
        };
        let half = core::f64::consts::PI;
        let it = oval(0.0, 1.0, 1.0, over(0.0, whole));
        let part = oval(0.0, 1.0, 1.0, over(0.5, 5.5));
        for (x, up, i) in [
            (1.0, 1.0, over(0.5, 5.5)),
            (-1.0, 1.0, over(0.5 - half, 5.5 - half)),
            (1.0, -1.0, over(-5.5, -0.5)),
        ] {
            let copy = oval(0.0, x, up, over(0.0, whole));
            let far = oval(4.0e-6, x, up, over(0.0, whole));
            assert_eq!(both(&it, &copy, &it), Nearer::Alike, "{x} {up}");
            let got = both(&it, &copy, &far);
            assert!(matches!(got, Nearer::First(_)), "{x} {up}: {got:?}");
            let own = oval(0.0, x, up, i);
            assert_eq!(both(&part, &own, &part), Nearer::Alike, "{x} {up}");
            let got = both(&part, &own, &oval(4.0e-6, x, up, i));
            assert!(matches!(got, Nearer::First(_)), "{x} {up}: {got:?}");
        }
    }

    /// What it costs is paid before: the least grant is enough and one less is not, and a stop set
    /// before ends it.
    #[test]
    fn the_reading_is_paid_for_and_stops() {
        let lines = [
            segment(0.0, 0.0, false),
            segment(1.0e-6, -1.0e-6, true),
            segment(5.0e-6, 9.0e-6, false),
        ];
        let bends = [
            bumped(0.0, 0.5e-6, false),
            bumped(-1.0e-6, 0.0, true),
            bumped(4.0e-6, 0.0, false),
        ];
        for [it, a, b] in [lines, bends] {
            let go = |limit: u64, stop: &Stop| {
                let (mut mine, mut budget) = (Budget::unlimited(), Budget::new(limit));
                let to = [(&a.0, &a.1), (&b.0, &b.1)];
                let got = nearer((&it.0, &it.1), to, &mut mine, &mut budget, stop);
                (got, budget.used())
            };
            let (got, used) = go(u64::MAX, &Stop::new());
            assert!(matches!(got, Ok(Nearer::First(_))), "{got:?}");
            assert_eq!(go(used, &Stop::new()).0.unwrap(), got.unwrap());
            for less in [used - 1, used / 2, 0] {
                let got = go(less, &Stop::new()).0;
                assert!(matches!(got, Err(StitchError::Exhausted { .. })), "{less}");
            }
            let stop = Stop::new();
            stop.set();
            assert!(matches!(go(u64::MAX, &stop).0, Err(StitchError::Cancelled)));
        }
    }
}
