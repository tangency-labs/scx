// Written for solidcorex. Apache-2.0.
//! The part of a curve between two of its parameters, as a `SWEPT_DISK_SOLID` names the part of its
//! directrix that the disc is swept along.
//!
//! ISO 10303-42 says how each curve counts its parameter. A line counts along its vector, a circle
//! by the angle in the unit of the file, a polyline by its points, a trimmed curve from its first
//! trim on, a spline by its knots and a replica as its parent. A composite curve counts along its
//! segments, each as long as the parameter of its curve runs, or as a
//! `REPARAMETRISED_COMPOSITE_CURVE_SEGMENT` says.

mod at;
mod cubic;
mod quadratic;
pub(crate) mod way;

pub(crate) use cubic::Cubic;
pub(crate) use quadratic::Quadratic;

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_p21::error::{EntityCause, InvalidValue};
use scx_p21::part42::geom::{Curve as FileCurve, Trim, TrimPreference};
use scx_p21::part42::read::MAX_GEOM_DEPTH;
use scx_p21::{Exchange, P21Error, Param};

use super::{
    COMPOSITE, DEEP, Fault, MAX_DEPTH, Made, Pieces, Source, Work, between_knots, go_on, near,
    parent_of, weight,
};
use crate::BuildError;
use crate::geom::bounded::{self, CurvePiece, Drawn, Feet, Rounded, Written};
use crate::geom::{self, NotMade};
use crate::import::{DirectrixFault, GeomCause};
use crate::skeleton::{fail, get, wrong};
use crate::units::Resolved;
use at::At;

/// A piece of a curve, between two corners of it where that is made of lines.
pub(crate) struct Stretch {
    /// The curve it is a piece of, one that is made of no other (entity id).
    pub entity: u64,
    /// The piece, run as the whole curve is.
    pub piece: CurvePiece,
    /// How far the points that its curve is made of are off.
    pub rounded: Rounded,
    /// The parameters of the whole that it is between.
    over: [At; 2],
    /// Whether it runs evenly along that.
    even: bool,
    /// How far (mm) the disc at either end of the piece may be from where the file's numbers put it.
    /// That is of the place alone: a segment that says how long it is changes `over`, not this.
    strays: [f64; 2],
    /// Whether a segment says how long it is, so that `over` has no doubt of the piece in it.
    stated: bool,
}

impl Stretch {
    /// How much of the parameter of the whole it takes.
    fn params(&self) -> f64 {
        let [lo, hi] = self.over;
        hi.minus(lo).value()
    }

    /// The open parabola that it is, which a wall is fitted along. One that is an arc within `zone`, as
    /// a spline with weights may be, is none: a disc is swept along that arc.
    pub(crate) fn quadratic(&self, zone: f64) -> Option<Quadratic> {
        let CurvePiece { curve, range } = &self.piece;
        match curve.as_arc(*range, zone) {
            Some(_) => None,
            None => Quadratic::of(&self.piece),
        }
    }

    /// Whether a wall has to be fitted along it: it is neither straight nor an arc within `zone`.
    pub(crate) fn is_free(&self, zone: f64) -> bool {
        let CurvePiece { curve, range } = &self.piece;
        match curve {
            Curve::Line(_) | Curve::Circle(_) => false,
            Curve::Nurbs(n) if n.degree() == 1 => false,
            _ => curve.as_arc(*range, zone).is_none(),
        }
    }

    /// The open cubic that it is, which a wall is fitted along.
    pub(crate) fn cubic(&self) -> Option<Cubic> {
        Cubic::of(&self.piece)
    }

    /// How far (mm) the disc of `radius` goes at most where an end of the piece, its `last` or its first,
    /// is moved by `off` of its own parameter, either way: any distance where that is not known.
    fn strays(&self, off: f64, last: bool, [radius, zone]: [f64; 2]) -> f64 {
        if off == 0.0 {
            return 0.0;
        }
        let CurvePiece { curve, range: r } = &self.piece;
        let by = match curve {
            // It may go past a corner, and be faster there.
            Curve::Nurbs(n) if n.degree() == 1 => {
                let at = if last { r.max() } else { r.min() };
                let over = n.domain();
                let a = (at - off).next_down().max(over.min());
                let b = (at + off).next_up().min(over.max());
                let from = curve.point(at);
                curve.farthest_from_segment(a, b, from, from)
            }
            _ => self.reaches(off / r.length(), last, [radius, zone]),
        };
        by.filter(|by| !by.is_nan()).unwrap_or(f64::INFINITY)
    }

    /// How far (mm) the disc at an end is off in all, where `by` is what the parameter it is asked at
    /// leaves in doubt or moves it by, and `strays` is of the piece: a length that was counted has the
    /// one in the other.
    fn off(&self, by: f64, strays: f64) -> f64 {
        if self.stated {
            by + strays
        } else {
            by.max(strays)
        }
    }

    /// How far (mm) any point of the disc of `radius` that faces along it is at most from where it is
    /// at its first point, or at its `last`, over so much (`part`, 1 for all) of it next to that. `None`
    /// where that is not known.
    ///
    /// On a circle the disc turns about the centre, so its rim goes farther than the curve.
    /// On a parabola or a spline the turn is counted too, and the curve past its ends, which may run
    /// faster there.
    fn reaches(&self, part: f64, last: bool, [radius, zone]: [f64; 2]) -> Option<f64> {
        let CurvePiece { curve, range: r } = &self.piece;
        let of = r.length() * part;
        let circle = curve.as_arc(*r, zone);
        if circle.is_none() && self.even {
            if let Some(quadratic) = Quadratic::of(&self.piece) {
                return Some(quadratic.reaches(part, radius));
            }
            if let Some(cubic) = self.cubic() {
                return cubic.reach(part, radius);
            }
            if let Curve::Nurbs(n) = curve
                && n.degree() != 1
            {
                let at = if last { r.max() } else { r.min() };
                return way::reach(n, at, of, radius);
            }
            if let Some(pace) = pace(&self.piece, radius) {
                return Some(of * pace);
            }
        }
        if of <= 0.0 {
            return Some(0.0);
        }
        // No less than all of it, also where that is less than the next double is away; and as much of
        // the curve past the end, where there is more.
        let whole = match curve {
            Curve::Nurbs(n) => n.domain(),
            _ => *r,
        };
        let at = if last { r.max() } else { r.min() };
        let a = (at - of).next_down().max(whole.min());
        let b = (at + of).next_up().min(whole.max());
        // A weighted spline of two points is made a line, which does not run at its parameter
        // (`geom::segment`): how far that is on the spline is not known from it.
        if matches!(curve, Curve::Line(_)) {
            return None;
        }
        let [first, end] = self.piece.ends();
        let from = if last { end } else { first };
        let far = curve.farthest_from_segment(a, b, from, from)?;
        let Some((circle, _)) = circle else {
            return Some(far);
        };
        let arc = circle.radius().mm();
        // The turn of the chord that is so long.
        let turn = 2.0 * fmath::asin((far / (2.0 * arc)).min(1.0));
        Some(turn * (arc + radius))
    }
}

/// The pieces of the curve `#id` between its parameters `span`, the first below the other, one after
/// another, read in the units of `context` on what is left of `budget`. And how far (mm) any point of
/// the disc of `radius` that is swept along it was moved for its ends: one past the end of the curve is
/// that end where this is no more than `allowed` (mm), and so is one as near before it where the curve
/// closes, or is not cut there; two so near a whole turn of a circle are one. Any other on the curve is
/// taken as it is, and refused where the numbers do not tell where that is
/// ([`DirectrixFault::Unsure`]).
///
/// # Errors
///
/// The fault of a curve that is not made, or [`BuildError::Directrix`]; [`BuildError::Exhausted`] past
/// the budget, and [`BuildError::Cancelled`] once the caller's stop is set.
pub(crate) fn part(
    ex: &Exchange,
    context: &Resolved,
    id: u64,
    span: [f64; 2],
    [radius, allowed]: [f64; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let mut of = Directrix {
        work: Work::on(ex, *budget),
        // A disc is held against the points of the file's own curves, so none is read that is made of
        // others.
        source: Source {
            locals: None,
            ..Source::of_space(ex, context)
        },
        made: Pieces::new(),
        near: near(context),
        allowed,
        radius,
        angle: context.units.ang,
    };
    let part = of.part(id, span, cx);
    // What was done is done, whether it is all made or not.
    *budget = of.work.budget.unwrap_or(*budget);
    part.map_err(|fault| of.work.ended(id, fault))
}

/// What the curves of a directrix are made with.
struct Directrix<'a> {
    work: Work<'a>,
    source: Source<'a>,
    made: Pieces,
    /// How far (mm) a point may be from the curve that it is said to be on.
    near: f64,
    /// How far (mm) a point of the solid may be moved.
    allowed: f64,
    /// The radius (mm) of the disc.
    radius: f64,
    /// The unit of the file's angles, in radians.
    angle: f64,
}

/// The curve under every trim and replica of `c`, and the largest number that trims it, 0 for points:
/// none where there is no trim.
fn under(mut c: &FileCurve) -> (&FileCurve, Option<f64>) {
    let mut trimmed = None;
    loop {
        c = match c {
            FileCurve::SurfaceCurve { curve_3d, .. } => curve_3d,
            FileCurve::Replica { parent, .. } => parent,
            FileCurve::Trimmed {
                basis,
                trim_1,
                trim_2,
                ..
            } => {
                for t in trim_1.iter().chain(trim_2) {
                    let t = if let Trim::Parameter(t) = t {
                        t.abs()
                    } else {
                        0.0
                    };
                    trimmed = Some(trimmed.map_or(t, |most: f64| most.max(t)));
                }
                basis
            }
            _ => return (c, trimmed),
        };
    }
}

impl Directrix<'_> {
    /// Charges `n` more things that are gone through, before they are.
    fn step(&mut self, n: usize, cx: &Cx<'_>) -> Made<()> {
        go_on(cx.stop)?;
        let Some(budget) = &mut self.work.budget else {
            return Ok(());
        };
        let n = u64::try_from(n).unwrap_or(u64::MAX);
        budget
            .charge(n)
            .map_err(|e| BuildError::Exhausted(e).into())
    }

    fn part(&mut self, id: u64, span: [f64; 2], cx: &mut Cx<'_>) -> Made<(Vec<Stretch>, f64)> {
        let e = get(self.work.ex, id)?;
        // Whether it counts from its first knot. All that is made of others counts from zero.
        let mut by_knots = false;
        if !COMPOSITE.into_iter().any(|n| e.has(n)) {
            let curve = self.curve(id, cx)?;
            let (under, trimmed) = under(&curve);
            let trimmed = trimmed.is_some();
            // Those have no ends of their own.
            let ends = trimmed || matches!(under, FileCurve::BSpline(_) | FileCurve::Polyline(_));
            if !ends {
                let round = matches!(under, FileCurve::Circle { .. } | FileCurve::Ellipse { .. });
                return self.endless(id, &curve, round, span, cx);
            }
            by_knots = !trimmed && matches!(under, FileCurve::BSpline(_));
        }
        let mut all = Vec::new();
        self.stretches(id, true, 0, cx, At::ZERO, &mut all)?;
        let first = all.first().filter(|_| by_knots);
        let first = At::of(first.map_or(0.0, |s| s.piece.range.min()));
        let span = span.map(|t| At::of(t).minus(first));
        let zone = cx.doc.resolution().zone().mm();
        cut(id, all, span, [zone, self.allowed, self.near], self.radius).map_err(Fault::Of)
    }

    /// The curve `#id`, which is not one of others after one another, read once what it lists is
    /// charged: a long polyline has very many points.
    fn curve(&mut self, id: u64, cx: &Cx<'_>) -> Made<Arc<FileCurve>> {
        let ex = self.work.ex;
        let mut of = id;
        // One of curves deeper in one another is refused by the read.
        for _ in 0..=MAX_GEOM_DEPTH {
            self.step(1, cx)?;
            let Some(e) = ex.get(of) else { break };
            let on = ON_ANOTHER.into_iter().find_map(|n| e.record(n));
            if let Some(next) = on.and_then(|p| p.get(1)?.as_ref_id()) {
                of = next;
                continue;
            }
            let lists = LISTING.into_iter().filter_map(|n| e.record(n)).flatten();
            let listed = lists.filter_map(Param::as_list).map(<[_]>::len).sum();
            self.step(listed, cx)?;
            break;
        }
        Ok(self.source.reader.curve(id)?)
    }

    /// The part of a curve with no ends, `round` one that closes.
    fn endless(
        &mut self,
        id: u64,
        curve: &Arc<FileCurve>,
        round: bool,
        span: [f64; 2],
        cx: &Cx<'_>,
    ) -> Made<(Vec<Stretch>, f64)> {
        let [from, to] = span.map(|t| if round { t * self.angle } else { t });
        let mut between = |to: f64| -> Made<Vec<CurvePiece>> {
            let part = FileCurve::Trimmed {
                basis: Arc::clone(curve),
                trim_1: vec![Trim::Parameter(from)],
                trim_2: vec![Trim::Parameter(to)],
                sense: true,
                preference: TrimPreference::Parameter,
            };
            let mut left = self.work.budget.unwrap_or_else(|| *cx.budget());
            let mut feet = Feet {
                near: self.near,
                scaled: self.source.scaled,
                budget: &mut left,
                stop: cx.stop,
                #[cfg(test)]
                looked_at: 0,
            };
            let pieces = bounded::pieces(&part, &mut feet);
            self.work.budget = Some(left);
            let pieces = pieces.map(|of| of.into_iter().map(|d| d.piece).collect());
            pieces.map_err(|why| {
                Fault::Of(if bounded::stopped(&why) {
                    BuildError::Cancelled
                } else {
                    why.at(id)
                })
            })
        };
        let (mut pieces, mut moved) = (between(to)?, 0.0);
        // An angle is rounded with all its turns, and a point far away as far as it is.
        let zone = cx.doc.resolution().zone().mm();
        let unsure = |p: &CurvePiece| {
            let far = p.ends().map(|p| p.x.abs() + p.y.abs() + p.z.abs());
            let turned = pace(p, self.radius).filter(|_| round).unwrap_or(0.0);
            let size = far[0] + far[1] + turned * (from.abs() + to.abs());
            let by = size * 4.0 * f64::EPSILON;
            by.is_nan() || by > zone
        };
        if pieces.iter().any(unsure) {
            let cause = DirectrixFault::Unsure;
            return Err(BuildError::Directrix { entity: id, cause }.into());
        }
        if round {
            let off = (to - from - TAU).abs();
            let pace = pieces.first().and_then(|p| pace(p, self.radius));
            let by = off * pace.unwrap_or(f64::INFINITY);
            if by <= self.allowed {
                moved = by;
                pieces = between(from + TAU)?;
            } else if to - from > TAU {
                let cause = DirectrixFault::Outside;
                return Err(BuildError::Directrix { entity: id, cause }.into());
            }
        }
        let stretch = |piece: CurvePiece| Stretch {
            entity: id,
            over: [piece.range.min(), piece.range.max()].map(At::of),
            piece,
            // A curve with no ends is made of no points.
            rounded: Rounded::default(),
            even: true,
            strays: [0.0; 2],
            stated: false,
        };
        Ok((pieces.into_iter().map(stretch).collect(), moved))
    }

    /// Adds the stretches of all of the curve `#id` to `out`, run as it is or, not `up`, the other
    /// way, its parameter counted from `start` on: where that ends.
    fn stretches(
        &mut self,
        id: u64,
        up: bool,
        depth: usize,
        cx: &mut Cx<'_>,
        start: At,
        out: &mut Vec<Stretch>,
    ) -> Made<At> {
        let ex = self.work.ex;
        let e = get(ex, id)?;
        self.step(1, cx)?;
        if let Some(name) = COMPOSITE.into_iter().find(|n| e.has(n)) {
            if depth >= MAX_DEPTH {
                let why = wrong(e, id, DEEP);
                return Err(Fault::Deep(BuildError::Malformed(Box::new(why))));
            }
            let listed = e.record(name).and_then(|p| p.get(1)?.as_list());
            self.step(listed.map_or(0, <[_]>::len), cx)?;
            let mut segments = self.work.list_while(id, name, 1, || go_on(cx.stop))?;
            if !up {
                segments.reverse();
            }
            let mut end = start;
            for segment in segments {
                let (same, parent) = parent_of(ex, segment)?;
                let (first, start) = (out.len(), end);
                end = self.stretches(parent, same == up, depth + 1, cx, start, out)?;
                if let Some(said) = length_of(ex, segment)? {
                    let (own, said) = (end.minus(start), At::of(said));
                    let place = |t: At| start.plus(t.minus(start).times_over(said, own));
                    end = start.plus(said);
                    let of = out.get_mut(first..).unwrap_or_default();
                    for s in &mut *of {
                        s.over = s.over.map(place);
                        s.stated = true;
                    }
                    if let Some(last) = of.last_mut() {
                        last.over[1] = end;
                    }
                }
            }
            return Ok(end);
        }
        let curve = self.curve(id, cx)?;
        let pieces =
            self.work
                .pieces(id, &mut self.source, &mut self.made, self.near, depth, cx)?;
        let mut run = Vec::new();
        self.work.run(&pieces, up, &mut run)?;
        let (under, trims) = under(&curve);
        // How much of the parameter of the piece is one of the file, where the numbers of the piece are
        // not the file's own: then each is rounded as the largest it was made of is.
        let rate = match under {
            FileCurve::Circle { .. } | FileCurve::Ellipse { .. } => Some(At::of(self.angle)),
            FileCurve::Line { vector, .. } => {
                let bad = NotMade::Bad(GeomCause::Placement);
                let rate = bounded::along_line(vector).ok_or_else(|| bad.at(id))?;
                let rate = At::of(rate).within(rate.abs() * 8.0 * f64::EPSILON);
                Some(At::of(1.0).over(rate))
            }
            _ => None,
        };
        let rounded = |r: Extent1d| {
            let most = trims.unwrap_or(0.0) + TAU + r.max().abs() + r.min().abs();
            most * 4.0 * f64::EPSILON
        };
        let params = |r: Extent1d| {
            let whole = At::of(r.max()).minus(At::of(r.min()));
            let Some(rate) = rate else { return whole };
            whole.within(rounded(r)).over(rate)
        };
        // One that is made a line or a polyline runs at another pace than that, but for one whose weights
        // are all the same.
        let weighted = |w: &[f64]| {
            w.windows(2)
                .any(|w| matches!(w, [a, b] if a.total_cmp(b).is_ne()))
        };
        let even =
            !matches!(under, FileCurve::BSpline(b) if b.weights.as_deref().is_some_and(weighted));
        let mut end = start;
        let zone = cx.doc.resolution().zone().mm();
        for Drawn { mut piece, written } in run {
            self.work.follow(weight(bounded::made_of(&piece)))?;
            // A spline of two points is made a line, which starts where its parameter is zero: that may
            // be so far away that its points are rounded by more than the zone, or lean a wide disc by
            // more. Those of the spline itself are counted from its own ends.
            if rate.is_none()
                && let Curve::Line(line) = &piece.curve
            {
                let most = piece.range.min().abs().max(piece.range.max().abs());
                let far = line.origin().to_vec().length() + line.direction().length() * most;
                let by = far * 4.0 * f64::EPSILON;
                let own = as_spline(&curve, &piece, &written, self.near).filter(|_| even);
                if let Some(own) = own {
                    piece = own;
                } else if by.is_nan() || by > zone {
                    let cause = DirectrixFault::Unsure;
                    return Err(BuildError::Directrix { entity: id, cause }.into());
                }
            }
            let mut ranges = straight(&piece).peekable();
            let mut first = true;
            while let Some(range) = ranges.next() {
                self.step(1, cx)?;
                self.work.follow(1)?;
                let from = end;
                let mut takes = params(range);
                // The knots between are the file's own; a rate has the trims in it.
                let ends = [first, ranges.peek().is_none()];
                if rate.is_none() && ends != [false; 2] {
                    takes = takes.within(written.off);
                }
                let lost = if rate.is_some() {
                    rounded(range)
                } else {
                    written.off
                };
                first = false;
                end = from.plus(takes);
                let piece = CurvePiece {
                    curve: piece.curve.clone(),
                    range,
                };
                // One that is still a spline of its own runs as that does.
                let own = matches!(&piece.curve, Curve::Nurbs(n) if n.degree() != 1);
                let mut s = Stretch {
                    entity: id,
                    piece,
                    rounded: written.rounded,
                    over: [from, end],
                    even: even || own,
                    strays: [0.0; 2],
                    stated: false,
                };
                let [starts, stops] = ends.map(|end| if end { lost } else { 0.0 });
                let of = [self.radius, zone];
                s.strays = [s.strays(starts, false, of), s.strays(stops, true, of)];
                out.push(s);
            }
        }
        Ok(end)
    }
}

/// `piece`, a line that the spline of two points under every trim of `c` was made, on the spline itself:
/// it is the same, at the same parameters. `None` where that is not told: of a replica, whose points
/// are moved, and where an end the file gives a point for is not `near` it there.
fn as_spline(
    mut c: &FileCurve,
    piece: &CurvePiece,
    written: &Written,
    near: f64,
) -> Option<CurvePiece> {
    loop {
        c = match c {
            FileCurve::SurfaceCurve { curve_3d, .. } => curve_3d,
            FileCurve::Trimmed { basis, .. } => basis,
            FileCurve::BSpline(_) | FileCurve::Polyline(_) => break,
            _ => return None,
        };
    }
    let Curve::Line(line) = &piece.curve else {
        return None;
    };
    let made = geom::curve(c).ok()?;
    let Curve::Nurbs(n) = &made else { return None };
    let [p, q] = n.points() else { return None };
    if n.degree() != 1 || !n.knot_vector().is_clamped() {
        return None;
    }
    let along = Point3::from_array(*q) - Point3::from_array(*p);
    let curve = if line.direction().dot(along) < 0.0 {
        made.reversed()
    } else {
        made
    };
    let own = CurvePiece {
        curve,
        range: piece.range,
    };
    let Curve::Nurbs(n) = &own.curve else {
        return None;
    };
    let over = n.domain();
    let within = over.min() <= own.range.min() && own.range.max() <= over.max();
    let meets = |(at, p): (Point3, Option<Point3>)| p.is_none_or(|p| at.distance(p) <= near);
    (within && own.ends().into_iter().zip(written.ends).all(meets)).then_some(own)
}

/// The curves made of the one that is their second attribute.
const ON_ANOTHER: [&str; 6] = [
    "TRIMMED_CURVE",
    "CURVE_REPLICA",
    "SURFACE_CURVE",
    "SEAM_CURVE",
    "INTERSECTION_CURVE",
    "BOUNDED_SURFACE_CURVE",
];

/// The records that list points, knots or weights of a curve.
const LISTING: [&str; 7] = [
    "POLYLINE",
    "B_SPLINE_CURVE",
    "B_SPLINE_CURVE_WITH_KNOTS",
    "RATIONAL_B_SPLINE_CURVE",
    "BEZIER_CURVE",
    "UNIFORM_CURVE",
    "QUASI_UNIFORM_CURVE",
];

/// How much of the parameter a segment of a composite curve takes, where the file says so of it.
fn length_of(ex: &Exchange, segment: u64) -> Result<Option<f64>, P21Error> {
    let e = get(ex, segment)?;
    let Some(p) = e.record("REPARAMETRISED_COMPOSITE_CURVE_SEGMENT") else {
        return Ok(None);
    };
    // Its own attribute, after those of the segment where it has them too.
    match p.last().and_then(Param::as_f64) {
        Some(length) if length > 0.0 && length.is_finite() => Ok(Some(length)),
        _ => {
            let why = EntityCause::Invalid(InvalidValue::SegmentLength);
            Err(fail(segment, why))
        }
    }
}

/// The ranges of `piece` that no knot of it is in, where it is made of lines; else all of it.
fn straight(piece: &CurvePiece) -> impl Iterator<Item = Extent1d> + '_ {
    let lines = matches!(&piece.curve, Curve::Nurbs(n) if n.degree() == 1);
    let all = (!lines).then_some(piece.range);
    let of = lines.then(|| between_knots(piece));
    all.into_iter().chain(of.into_iter().flatten())
}

/// How many millimetres any point of the disc of `radius` that faces along `piece` goes at most for one
/// of its own parameter on a line, circle or ellipse.
fn pace(piece: &CurvePiece, radius: f64) -> Option<f64> {
    let pace = match &piece.curve {
        Curve::Circle(c) => c.radius().mm() + radius,
        Curve::Ellipse(e) => {
            // Centre speed <= major, tangent turn per radian <= major / minor.
            let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
            a.max(b) * (1.0 + radius / a.min(b))
        }
        Curve::Nurbs(n) if n.degree() != 1 => return None,
        Curve::Line(_) | Curve::Nurbs(_) => {
            let [a, b] = piece.ends();
            a.distance(b) / piece.range.length()
        }
        _ => return None,
    };
    (pace > 0.0).then_some(pace)
}

/// Where a disc is swept from or to on the stretches of a curve.
#[derive(Clone, Copy)]
enum End {
    /// Where the curve starts or ends.
    Curve,
    At(At),
}

/// Where a parameter is from a stretch.
#[derive(Clone, Copy)]
enum Place {
    Before,
    /// So much of it from its start: 0 there, and 1 at its end.
    On(f64),
    After,
}

/// Where the parameter `t` is from the stretch `s`, and how far (mm) the disc of `radius` may be from
/// there at most. The same as an end where the numbers do not tell them apart; where they do not tell
/// the ends apart either, all that the stretch is long is in doubt.
///
/// None where they leave more than `zone` in doubt, or it is not known how much.
fn on(s: &Stretch, t: At, [radius, zone]: [f64; 2]) -> Option<(Place, f64)> {
    let [lo, hi] = s.over;
    let (after, before) = (t.minus(lo), hi.minus(t));
    let doubt = after.off().max(before.off());
    if !doubt.is_finite() {
        return None;
    }
    if after.value() < -after.off() {
        return Some((Place::Before, 0.0));
    }
    if before.value() < -before.off() {
        return Some((Place::After, 0.0));
    }
    let edge = if after.value() <= after.off() {
        Some(0.0)
    } else {
        (before.value() <= before.off()).then_some(1.0)
    };
    let params = s.params();
    let part = |of: f64| {
        if of < params { of / params } else { 1.0 }
    };
    // And what the parameter of the piece itself is rounded by there.
    let r = s.piece.range;
    let own = if edge.is_some() {
        0.0
    } else {
        2.0 * f64::EPSILON * r.min().abs().max(r.max().abs()) / r.length()
    };
    let at = Place::On(edge.unwrap_or_else(|| part(after.value())));
    // Nothing is in doubt where the file's own numbers meet at an end.
    if doubt == 0.0 && own == 0.0 {
        return Some((at, 0.0));
    }
    let by = (part(2.0 * doubt) + own).min(1.0);
    let of = |last| s.reaches(by, last, [radius, zone]);
    let most = of(false).zip(of(true)).map(|(a, b)| a.max(b))?;
    (most <= zone).then_some((at, most))
}

/// The parts of `all`, the stretches of the curve `#id`, between its parameters `span`, which count
/// from the first of them; and how far the disc of `radius` was moved for its ends, by no more than is
/// `allowed`, and where the curve can be cut there by no more than `zone` or than `near`, how far a
/// point may be from the curve that it is on ([`part`]).
fn cut(
    id: u64,
    all: Vec<Stretch>,
    [from, to]: [At; 2],
    [zone, allowed, near]: [f64; 3],
    radius: f64,
) -> Result<(Vec<Stretch>, f64), BuildError> {
    let fault = |entity, cause| Err(BuildError::Directrix { entity, cause });
    let (Some(start), Some(end)) = (all.first(), all.last()) else {
        return fault(id, DirectrixFault::Outside);
    };
    let past = [At::ZERO.minus(from), to.minus(end.over[1])];
    // How far (mm) the disc is at most at an end that is so far from that of the curve from where it is
    // there; any distance where that is farther than the stretch there is long.
    let apart = |s: &Stretch, past: At, last: bool| {
        let off = past.value().abs() + past.off();
        let params = s.params();
        let part = if off == 0.0 { 0.0 } else { off / params };
        let near = (off <= params).then(|| s.reaches(part, last, [radius, zone]));
        near.flatten().unwrap_or(f64::INFINITY)
    };
    let closes = start.piece.ends()[0].distance(end.piece.ends()[1]) <= allowed;
    let moved = [apart(start, past[0], false), apart(end, past[1], true)];
    // Whether an end is so near that of the curve that it is that; `on` the curve, it can be cut there.
    let is_end = |by: f64, past: At, s: &Stretch| {
        let cut = past.value() < 0.0 && !closes && s.even;
        by <= if cut { zone.min(near) } else { allowed }
    };
    let is_ends = [
        is_end(moved[0], past[0], start),
        is_end(moved[1], past[1], end),
    ];
    for (past, is_end) in past.into_iter().zip(is_ends) {
        if !is_end && !past.off().is_finite() {
            return fault(id, DirectrixFault::Unsure);
        }
        // `NaN` is on no curve.
        let on = past.value() <= past.off();
        if !is_end && !on {
            return fault(id, DirectrixFault::Outside);
        }
    }
    let [from, to] = [(from, is_ends[0]), (to, is_ends[1])]
        .map(|(t, is_end)| if is_end { End::Curve } else { End::At(t) });
    let mut out = Vec::new();
    // How far (mm) the disc may be from each end in all: stretches one after another whose ends the
    // numbers do not tell apart may each be short, and are not together.
    let mut doubt = [0.0; 2];
    for mut s in all {
        let place = |end: End, whole: Place| match end {
            End::Curve => Some((whole, 0.0)),
            End::At(t) => on(&s, t, [radius, zone]),
        };
        let ends = place(from, Place::Before).zip(place(to, Place::After));
        let Some([(from, a), (to, b)]) = ends.map(<[_; 2]>::from) else {
            // How far a disc is on a spline that does not run evenly is not known.
            let cause = if s.even {
                DirectrixFault::Unsure
            } else {
                DirectrixFault::Kind
            };
            return fault(s.entity, cause);
        };
        doubt = [doubt[0] + a, doubt[1] + b];
        if doubt.iter().any(|by| *by > zone) {
            return fault(s.entity, DirectrixFault::Unsure);
        }
        let from = match from {
            Place::Before => 0.0,
            Place::On(at) => at,
            Place::After => continue,
        };
        let to = match to {
            Place::Before => continue,
            Place::On(at) => at,
            Place::After => 1.0,
        };
        if from >= 1.0 || to <= 0.0 {
            continue;
        }
        if from > 0.0 || to < 1.0 {
            if !s.even {
                return fault(s.entity, DirectrixFault::Kind);
            }
            let r = s.piece.range;
            let at = |part: f64| r.min() + r.length() * part;
            let start = if from > 0.0 { at(from) } else { r.min() };
            let end = if to < 1.0 { at(to) } else { r.max() };
            let Some(range) = Extent1d::new(start, end) else {
                continue;
            };
            s.piece.range = range;
        }
        // Between its ends a piece is off by no more than at one of them.
        let most = s.strays[0].max(s.strays[1]);
        if from > 0.0 {
            s.strays[0] = most;
        }
        if to < 1.0 {
            s.strays[1] = most;
        }
        out.push(s);
    }
    let (Some(first), Some(last)) = (out.first(), out.last()) else {
        return fault(id, DirectrixFault::Outside);
    };
    let ends = [
        (first, first.strays[0], moved[0], doubt[0], is_ends[0]),
        (last, last.strays[1], moved[1], doubt[1], is_ends[1]),
    ];
    let mut off = [0.0; 2];
    for (off, (s, strays, moved, doubt, is_end)) in off.iter_mut().zip(ends) {
        let (by, most) = if is_end {
            (moved, allowed)
        } else {
            (doubt, zone)
        };
        *off = s.off(by, strays);
        if off.is_nan() || *off > most {
            return fault(s.entity, DirectrixFault::Unsure);
        }
    }
    // A fitted wall reports the wall bound even below the zone. Include
    // uncertainty in the interior cuts as well as a snap to a curve end.
    let by = off.into_iter().zip(is_ends).filter(|(_, end)| *end);
    let mut most = by.map(|(by, _)| by).fold(0.0, f64::max);
    if out.iter().any(|s| s.is_free(zone)) {
        most = most.max(off[0]).max(off[1]);
    }
    Ok((out, most))
}
