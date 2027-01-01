// Written for solidcorex. Apache-2.0.

//! The columns of a sheet through sections given curve by curve, paired by the share of the way
//! along them (issue 1497).
//!
//! Curve `k` of every section makes column `k`, but how many parts an arc was drawn in is nothing of
//! its shape. Where two columns run on along one circle, one ellipse or one line in every section,
//! and every section is cut there at the same share of the way, they are one: the sheet is the one
//! through the curves drawn whole. Cut at different shares, the caller pairs the places it cut at,
//! and they stay. Sections that are each one circle or ellipse all round are whole whatever the
//! cuts, with no corner to pair ([`ring`]).
//!
//! Along one column the sections are paired by their rational forms, whose spans are of equal
//! angle. Forms of as many spans in every section pair equal shares of the arcs at the end of each.

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::error::LoftError;
use super::nurbs::quarters;
use super::parts::FULL_TURN;
use crate::PatchSide;

/// A section as its pieces run: the side each is, in their order, and whether every one runs
/// against it. No sides for a section that is a point, which any column's fit.
pub(super) struct Sides {
    pub(super) of: Vec<PatchSide>,
    pub(super) turned: bool,
}

/// Columns of a sheet that are one.
pub(super) struct Column {
    /// The pieces along it, in order.
    pub(super) pieces: Vec<usize>,
    /// For each section, the side they are together; none for a point.
    pub(super) on: Vec<Option<PatchSide>>,
}

impl Column {
    /// The side `on` of the column over `[0, 1]`: an arc in as many spans as the one that turns
    /// farthest needs. `None` where the form of the side as given is taken.
    pub(super) fn form(&self, on: &PatchSide) -> Result<Option<NurbsCurve<3>>, LoftError> {
        let arcs = self.on.iter().flatten().filter(|s| round(&s.curve));
        let most = arcs.map(|s| s.interval.length()).fold(0.0, f64::max);
        let count = quarters(most);
        match &on.curve {
            // (also as given: carried onto its interval and back the joints of its spans miss the other
            // sections' by a rounding, and a sliver wall would lie between the two)
            c if round(c) => arc(on, count as usize),
            Curve::Line(l) if self.pieces.len() > 1 => {
                let ends = [on.interval.min(), on.interval.max()].map(|t| l.point(t).to_array());
                let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
                Ok(Some(NurbsCurve::new(knots, ends.to_vec(), None)?))
            }
            _ => Ok(None),
        }
    }

    /// What this column and then `next` are on, if they are one.
    fn and(&self, next: &Self, turned: &[bool], zone: f64) -> Option<Vec<Option<PatchSide>>> {
        let mut on = Vec::with_capacity(self.on.len());
        let mut share = None;
        for ((a, b), &turned) in self.on.iter().zip(&next.on).zip(turned) {
            let (Some(a), Some(b)) = (a, b) else {
                on.push(None);
                continue;
            };
            let (first, second) = if turned { (b, a) } else { (a, b) };
            let (whole, at) = along(first, second, zone)?;
            let own = if turned { 1.0 - at } else { at };
            let length = whole.interval.length() * reach(&whole.curve);
            if (own - *share.get_or_insert(own)).abs() * length > zone {
                return None;
            }
            on.push(Some(whole));
        }
        // Lines alone make the same sheet either way.
        if !on.iter().flatten().any(|s| round(&s.curve)) {
            return None;
        }
        Some(on)
    }
}

/// The columns of `sections`, `count` pieces each, `round` where they are closed: the last may then
/// run on along the first, and the sheet starts where that one does.
pub(super) fn columns(sections: &[Sides], count: usize, round: bool, zone: f64) -> Vec<Column> {
    let turned: Vec<bool> = sections.iter().map(|s| s.turned).collect();
    let mut out: Vec<Column> = Vec::with_capacity(count);
    for j in 0..count {
        let next = Column {
            pieces: vec![j],
            on: sections.iter().map(|s| s.of.get(j).cloned()).collect(),
        };
        match out.last_mut() {
            Some(last) if let Some(on) = last.and(&next, &turned, zone) => {
                last.on = on;
                last.pieces.push(j);
            }
            _ => out.push(next),
        }
    }
    if let ([first, .., last], true) = (out.as_slice(), round)
        && let Some(on) = last.and(first, &turned, zone)
        && let Some(mut both) = out.pop()
        && let Some(first) = out.first_mut()
    {
        both.on = on;
        both.pieces.append(&mut first.pieces);
        *first = both;
    }
    // An end of a whole arc is where its last part's was to within the zone, and the next column's
    // start must be there too.
    let next = out.iter().cycle().skip(1);
    let ends = out.len().saturating_sub(usize::from(!round));
    let meet = out.iter().zip(next).take(ends).all(|(a, b)| {
        a.on.iter()
            .zip(&b.on)
            .zip(&turned)
            .all(|((a, b), &turned)| {
                let (Some(a), Some(b)) = (a, b) else {
                    return true;
                };
                let (a, b) = if turned { (b, a) } else { (a, b) };
                let (from, to) = (
                    a.curve.point(a.interval.max()),
                    b.curve.point(b.interval.min()),
                );
                from.distance(to) <= zone
            })
    });
    if meet {
        out
    } else {
        let one = |j| Column {
            pieces: vec![j],
            on: sections.iter().map(|s| s.of.get(j).cloned()).collect(),
        };
        (0..count).map(one).collect()
    }
}

/// The one closed circle or ellipse the pieces of a section are, if they are, from where the first
/// starts.
pub(super) fn ring(of: &Sides, zone: f64) -> Option<PatchSide> {
    let mut sides: Vec<&PatchSide> = of.of.iter().collect();
    if of.turned {
        sides.reverse();
    }
    let (first, rest) = sides.split_first()?;
    let start = (*first).clone();
    let on = rest
        .iter()
        .try_fold(start, |on, s| along(&on, s, zone).map(|w| w.0))?;
    let closed = round(&on.curve) && (on.interval.length() - TAU).abs() <= FULL_TURN;
    closed.then_some(on)
}

/// Whether `c` is a circle or an ellipse.
fn round(c: &Curve) -> bool {
    matches!(c, Curve::Circle(_) | Curve::Ellipse(_))
}

/// How far one of `c`'s parameter reaches at most.
fn reach(c: &Curve) -> f64 {
    match c {
        Curve::Circle(c) => c.radius().mm(),
        Curve::Ellipse(e) => e.semi_x().mm().max(e.semi_y().mm()),
        Curve::Line(l) => l.direction().length(),
        _ => 0.0,
    }
}

/// The arc `side` of a circle or an ellipse as `count` rational quadratic spans of equal angle over
/// `[0, 1]`; `None` for any other curve, and where a span would be half a turn or more.
fn arc(side: &PatchSide, count: usize) -> Result<Option<NurbsCurve<3>>, LoftError> {
    let (c, on) = (&side.curve, &side.interval);
    let centre = match c {
        Curve::Circle(c) => c.frame().origin(),
        Curve::Ellipse(e) => e.frame().origin(),
        _ => return Ok(None),
    };
    let n = count as f64;
    let w = fmath::cos(on.length() / (2.0 * n));
    if count == 0 || w.is_nan() || w <= 0.0 {
        return Ok(None);
    }
    let at = |k: usize| c.point(on.min() + on.length() * (k as f64 / (2.0 * n)));
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    let mut push = |p: Point3, w: f64| {
        points.push(p.to_array());
        weights.push(w);
    };
    for k in 0..count {
        push(at(2 * k), 1.0);
        push(centre + (at(2 * k + 1) - centre) / w, w);
    }
    push(c.point(on.max()), 1.0);
    let mut knots = vec![0.0; 3];
    for k in 1..count {
        knots.extend([k as f64 / n; 2]);
    }
    knots.extend([1.0; 3]);
    let knots = KnotVector::new(2, knots)?;
    Ok(Some(NurbsCurve::new(knots, points, Some(weights))?))
}

/// The side along `a` and then `b`, and the share of it `a` is, if `b` starts where `a` ends and
/// goes on along its circle, ellipse or line the same way, no point of the one farther than `zone`
/// from the other's, and once round at most.
fn along(a: &PatchSide, b: &PatchSide, zone: f64) -> Option<(PatchSide, f64)> {
    if let (Curve::Line(c), Curve::Line(d)) = (&a.curve, &b.curve) {
        let [p, q] = [a.interval.min(), a.interval.max()].map(|t| c.point(t));
        let [r, s] = [b.interval.min(), b.interval.max()].map(|t| d.point(t));
        let on = Line::through(p, s).ok()?;
        let way = s - p;
        let share = (q - p).dot(way) / way.dot(way);
        let straight = (p + way * share).distance(q) <= zone && share > 0.0 && share < 1.0;
        let on = PatchSide::new(Curve::Line(on), Extent1d::new(0.0, 1.0)?);
        return (straight && q.distance(r) <= zone).then_some((on, share));
    }
    let off = match (&a.curve, &b.curve) {
        (Curve::Circle(c), Curve::Circle(d)) => {
            let (r, s) = (c.radius().mm(), d.radius().mm());
            let axis = |c: &Circle| c.frame().z().as_vec() * c.sense().sign();
            c.frame().origin().distance(d.frame().origin())
                + (r - s).abs()
                + r * (axis(c) - axis(d)).length()
        }
        (Curve::Ellipse(c), Curve::Ellipse(d)) => {
            let ([p, q], [s, t]) = (axes(c), axes(d));
            // Each axis of the one is an axis of the other, either way along it.
            let same = |p: Vec3, q: Vec3| (p - q).length().min((p + q).length());
            let turned = same(p, t) + same(q, s);
            let way =
                |[p, q]: [Vec3; 2], e: &Ellipse| p.cross(q).dot(axis_of(c)) * e.sense().sign();
            if way([p, q], c) * way([s, t], d) <= 0.0 {
                return None;
            }
            c.frame().origin().distance(d.frame().origin()) + (same(p, s) + same(q, t)).min(turned)
        }
        _ => return None,
    };
    let (from, turn) = (a.interval.min(), a.interval.length() + b.interval.length());
    if off > zone || turn > TAU + FULL_TURN {
        return None;
    }
    // Once round is a whole turn exactly, for the side to be read as the full circle.
    let share = a.interval.length() / turn;
    let turn = if (turn - TAU).abs() <= FULL_TURN {
        TAU
    } else {
        turn
    };
    let on = PatchSide::new(a.curve.clone(), Extent1d::new(from, from + turn)?);
    let meets = |s: &PatchSide, t: f64, q: &PatchSide, u: f64| {
        s.curve.point(t).distance(q.curve.point(u)) <= zone
    };
    (meets(a, a.interval.max(), b, b.interval.min())
        && meets(&on, on.interval.max(), b, b.interval.max()))
    .then_some((on, share))
}

/// The semi-axes of `e`.
fn axes(e: &Ellipse) -> [Vec3; 2] {
    let f = e.frame();
    [
        f.x().as_vec() * e.semi_x().mm(),
        f.y().as_vec() * e.semi_y().mm(),
    ]
}

/// The normal `e`'s frame turns about.
fn axis_of(e: &Ellipse) -> Vec3 {
    e.frame().z().as_vec()
}
